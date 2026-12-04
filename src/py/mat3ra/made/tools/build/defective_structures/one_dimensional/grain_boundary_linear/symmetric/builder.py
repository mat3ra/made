import itertools
from typing import List, Tuple

import numpy as np
from mat3ra.made.material import Material
from scipy.optimize import least_squares, linear_sum_assignment
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import shortest_path
from scipy.spatial import Delaunay, cKDTree

from ......analyze.interface.grain_boundary import SymmetricGrainBoundaryLinearAnalyzer
from ......analyze.rings import HOME_BLOCK, get_columns
from ......analyze.utils import IMAGE_SHIFTS, get_in_plane_periodic_images
from ......build_components import MaterialWithBuildMetadata
from ......build_components.entities.reusable.three_dimensional.mirror_stack.builder import MirrorStackBuilder
from ......operations.core.unary import mirror, supercell
from ......utils import unwrap
from .configuration import SymmetricGrainBoundaryLinearConfiguration

SAME_CIRCLE_TOLERANCE = 1e-3
# Second neighbours, at √3 × bond length, keep non-bonded atoms apart; bonds count in full.
# The largest weight that passes every 4|8 row; 0.25 fails (6,1).
SECOND_NEIGHBOR_WEIGHT = 0.2


def get_ring_centre_layer(crystal: Material) -> Material:
    # The honeycomb's empty site: 2B − A of its first two atoms.
    layer = crystal.clone()
    layer.to_crystal()
    first, second = np.array(layer.basis.coordinates.values)[:2]
    layer.basis.filter_atoms_by_ids([layer.basis.elements.ids[0]])
    layer.set_coordinates([(2 * second - first).tolist()])
    return layer


def get_columns_in_cell(material: Material) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    # In the rectangular cell's frame (Angstrom), elements as indices.
    columns, column_of_atom, elements, vectors = get_columns(material)
    cell = np.linalg.norm(vectors, axis=1)
    return columns * cell, column_of_atom, np.unique(elements, return_inverse=True)[1], cell


def get_home_triangles(simplices: np.ndarray, number_of_centres: int) -> np.ndarray:
    # Each triangle once: the copy whose lowest-numbered centre lies in the home cell.
    lowest = simplices[np.arange(len(simplices)), np.argmin(simplices % number_of_centres, axis=1)]
    return lowest // number_of_centres == HOME_BLOCK


def get_ring_sizes(simplices: np.ndarray, number_of_centres: int) -> np.ndarray:
    home_corners = simplices[get_home_triangles(simplices, number_of_centres)].ravel() % number_of_centres
    return np.bincount(home_corners, minlength=number_of_centres)


def get_diagonal(corners: List[int], number_of_centres: int) -> tuple:
    # (centre, centre, cell shift between them): the same in every periodic copy.
    images, centres = np.divmod(corners, number_of_centres)
    first, second = sorted(range(2), key=lambda index: (centres[index], tuple(IMAGE_SHIFTS[images[index]])))
    return int(centres[first]), int(centres[second]), tuple(IMAGE_SHIFTS[images[second]] - IMAGE_SHIFTS[images[first]])


def get_shared_circles(points: np.ndarray, triangulation: Delaunay, number_of_centres: int) -> List[tuple]:
    """
    Pairs of neighbouring triangles whose four centres lie on one circle, keyed by their two possible diagonals, each
    circle once if a periodic copy touches the home cell. Delaunay picks either diagonal there arbitrarily, and the pick
    decides the rings (5|7 against 4|8), so these are the choices the builder makes itself.
    """
    simplices, neighbors = triangulation.simplices, triangulation.neighbors
    corners = points[simplices]
    edges = corners[:, 1:] - corners[:, :1]
    # pinv: the 3x3 images' hull holds flat triangles.
    circumcentres = corners[:, 0] + (np.linalg.pinv(2 * edges) @ (edges**2).sum(axis=2)[..., None])[..., 0]
    circumcentre_distances = np.linalg.norm(circumcentres[:, None, :] - circumcentres[neighbors], axis=2)
    later_neighbors = neighbors > np.arange(len(simplices))[:, None]
    first_triangles, neighbor_slots = np.nonzero((circumcentre_distances < SAME_CIRCLE_TOLERANCE) & later_neighbors)
    circles: dict = {}
    for first, second in zip(first_triangles, neighbors[first_triangles, neighbor_slots]):
        shared = sorted(set(simplices[first]) & set(simplices[second]))
        opposite = sorted(set(simplices[first]) ^ set(simplices[second]))
        current = get_diagonal(shared, number_of_centres)
        diagonals = tuple(sorted((current, get_diagonal(opposite, number_of_centres))))
        circles.setdefault(diagonals, []).append((first, second, shared, opposite, current))
    return [
        (diagonals, copies)
        for diagonals, copies in circles.items()
        if any(HOME_BLOCK in simplices[[first, second]] // number_of_centres for first, second, *_ in copies)
    ]


def get_resolved_simplices(simplices: np.ndarray, circles: List[tuple], picks: np.ndarray) -> np.ndarray:
    resolved = simplices.copy()
    for (diagonals, copies), pick in zip(circles, picks):
        for first, second, shared, opposite, current in copies:
            if current != diagonals[pick]:
                resolved[first], resolved[second] = [*opposite, shared[0]], [*opposite, shared[1]]
    return resolved


def get_line_picks(
    simplices: np.ndarray, circles: List[tuple], on_line: np.ndarray, centres_on_line: np.ndarray
) -> List[np.ndarray]:
    """
    The diagonal picks at one line's shared circles with the fewest odd, then defect, rings at that line: the 4|8 core
    where one exists, so that a rebuild from xy_shift alone finds it again. Each line is tried by itself, since trying
    both together costs 2 to the power of all their circles.
    """
    scored = []
    for choice in itertools.product((0, 1), repeat=int(on_line.sum())):
        picks = np.zeros(len(circles), dtype=int)
        picks[on_line] = choice
        ring_sizes = get_ring_sizes(get_resolved_simplices(simplices, circles, picks), len(centres_on_line))
        ring_sizes = ring_sizes[centres_on_line]
        scored.append(((int(np.sum(ring_sizes % 2)), int(np.sum(ring_sizes != 6))), picks))
    fewest = min(score for score, _ in scored)
    return [picks for score, picks in scored if score == fewest]


def get_triangulations(centres: np.ndarray, cell: np.ndarray) -> Tuple[np.ndarray, List[np.ndarray]]:
    """
    The triangulations of the ring centres and their periodic images: one per combination of the two lines' best
    picks, since picks that tie on rings can still differ in homo bonds, which only the network score sees.
    """
    points = get_in_plane_periodic_images(centres, np.diag(cell))
    triangulation = Delaunay(points)
    circles = get_shared_circles(points, triangulation, len(centres))
    line_of_centre = np.round(centres[:, 0] / cell[0] * 2).astype(int) % 2
    line_of_circle = np.array([line_of_centre[diagonals[0][0]] for diagonals, _ in circles], dtype=int)
    picks_by_line = [
        get_line_picks(triangulation.simplices, circles, line_of_circle == line, line_of_centre == line)
        for line in (0, 1)
    ]
    resolutions = [first + second for first, second in itertools.product(*picks_by_line)]
    return points, [get_resolved_simplices(triangulation.simplices, circles, picks) for picks in resolutions]


def get_sites_and_bonds(points: np.ndarray, simplices: np.ndarray, cell: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    home = get_home_triangles(simplices, len(points) // len(IMAGE_SHIFTS))
    centroids = points[simplices].mean(axis=1)
    sites = centroids[home]
    site_of_triangle = cKDTree(np.mod(sites, cell) % cell, boxsize=cell).query(np.mod(centroids, cell) % cell)[1]
    edges = np.sort(simplices[:, [[0, 1], [1, 2], [2, 0]]].reshape(-1, 2), axis=1)
    order = np.lexsort((edges[:, 1], edges[:, 0]))
    shared = np.flatnonzero(np.all(edges[order[1:]] == edges[order[:-1]], axis=1))
    triangle_pairs = np.column_stack([order[shared], order[shared + 1]]) // 3
    triangle_pairs = triangle_pairs[home[triangle_pairs].any(axis=1)]
    return sites, np.unique(np.sort(site_of_triangle[triangle_pairs], axis=1), axis=0)


def get_bond_vectors(sites: np.ndarray, pairs: np.ndarray, cell: np.ndarray) -> np.ndarray:
    separations = sites[pairs[:, 0]] - sites[pairs[:, 1]]
    return separations - cell * np.round(separations / cell)


def get_site_of_column(
    columns: np.ndarray, column_elements: np.ndarray, sites: np.ndarray, bonds: np.ndarray, cell: np.ndarray
) -> np.ndarray:
    """
    Each column on its own site, at the least total distance. On a two-colourable network (the 4|8 core) each element
    keeps one colour, because nearest sites alone put like atoms together; the colours are flipped to the orientation
    most columns already sit on, so atoms move the least. Otherwise all colours are 0 and the distances alone decide.
    """
    separations = columns[:, None, :] - sites[None, :, :]
    distances = np.linalg.norm(separations - cell * np.round(separations / cell), axis=2)
    graph = coo_matrix((np.ones(len(bonds)), (bonds[:, 0], bonds[:, 1])), shape=(len(sites), len(sites)))
    colours = shortest_path(graph, directed=False, unweighted=True, indices=0).astype(int) % 2
    colours *= int(not np.any(colours[bonds[:, 0]] == colours[bonds[:, 1]]))
    colours ^= int(np.mean(column_elements[np.argmin(distances, axis=0)] != colours) > 0.5)
    return linear_sum_assignment(distances + distances.sum() * (column_elements[:, None] != colours[None, :]))[1]


def get_network(columns: np.ndarray, column_elements: np.ndarray, centres: np.ndarray, cell: np.ndarray) -> tuple:
    """
    ((homo bonds, longest bond), sites, bonds, site of each column, ring sizes) of the triangulation with the lowest
    score: the fewest homo bonds (B–B, N–N cost energy), then the least strained (the shortest longest bond).
    """
    points, triangulations = get_triangulations(centres, cell)
    networks = []
    for simplices in triangulations:
        sites, bonds = get_sites_and_bonds(points, simplices, cell)
        site_of_column = get_site_of_column(columns, column_elements, sites, bonds, cell)
        site_elements = np.empty(len(sites), dtype=int)
        site_elements[site_of_column] = column_elements
        homo_bonds = int(np.sum(site_elements[bonds[:, 0]] == site_elements[bonds[:, 1]]))
        longest_bond = float(np.linalg.norm(get_bond_vectors(sites, bonds, cell), axis=1).max())
        networks.append(
            ((homo_bonds, longest_bond), sites, bonds, site_of_column, get_ring_sizes(simplices, len(centres)))
        )
    return min(networks, key=lambda network: network[0])


def get_distance_deviations(
    moving_positions: np.ndarray,
    sites: np.ndarray,
    moving: np.ndarray,
    pairs: np.ndarray,
    cell: np.ndarray,
    targets: np.ndarray,
    weights: np.ndarray,
) -> np.ndarray:
    sites = sites.copy()
    sites[moving] = moving_positions.reshape(-1, 2)
    return weights * (np.linalg.norm(get_bond_vectors(sites, pairs, cell), axis=1) - targets)


def get_settled_sites(sites: np.ndarray, bonds: np.ndarray, cell: np.ndarray, bond_length: float) -> np.ndarray:
    """
    Sites within two lattice constants of a line, moved towards bond length from their neighbours and √3 × it from
    second ones. The band reaches past the sites the network moved: settling only those fails the ring read-back at
    (4,1), (5,2).
    """
    half_edges = np.concatenate([bonds, bonds[:, ::-1]])
    neighbors = half_edges[np.argsort(half_edges[:, 0], kind="stable"), 1].reshape(-1, 3)
    second_neighbors = np.unique(np.sort(neighbors[:, [[0, 1], [1, 2], [0, 2]]].reshape(-1, 2), axis=1), axis=0)
    pairs = np.vstack([bonds, second_neighbors])
    targets = np.r_[np.full(len(bonds), bond_length), np.full(len(second_neighbors), np.sqrt(3) * bond_length)]
    weights = np.r_[np.ones(len(bonds)), np.full(len(second_neighbors), SECOND_NEIGHBOR_WEIGHT)]
    line_spacing = cell[0] / 2
    distances_to_line = np.abs((sites[:, 0] + line_spacing / 2) % line_spacing - line_spacing / 2)
    moving = np.flatnonzero(distances_to_line < 2 * np.sqrt(3) * bond_length)
    arguments = (sites, moving, pairs, cell, targets, weights)
    settled = sites.copy()
    settled[moving] = least_squares(get_distance_deviations, sites[moving].ravel(), args=arguments).x.reshape(-1, 2)
    return settled


class SymmetricGrainBoundaryLinearBuilder(MirrorStackBuilder):
    """
    A hexagonal layer and its mirror image stacked across the line (x) and slid along it (xy_shift), the atoms then
    moved onto the boundary's ring network (Ophus et al., PRB 92, 205402, 2015): one site at the centroid of each
    Delaunay triangle of the stacked ring centres, each column of atoms on its own site (nothing created or removed),
    the sites within two lattice constants of a line settled.
    """

    _ConfigurationType = SymmetricGrainBoundaryLinearConfiguration

    @property
    def name_suffix(self) -> str:
        return "Symmetric Grain Boundary"

    def get_ring_centres(self, configuration: SymmetricGrainBoundaryLinearConfiguration) -> MaterialWithBuildMetadata:
        grain_configuration = configuration.stack_components[1]
        centres = supercell(get_ring_centre_layer(grain_configuration.crystal), unwrap(grain_configuration.matrix))
        return super()._stack_grains(centres, mirror(centres, grain_configuration.mirror_axis), configuration)

    def _stack_grains(
        self, grain: Material, mirrored_grain: Material, configuration: SymmetricGrainBoundaryLinearConfiguration
    ) -> MaterialWithBuildMetadata:
        grains = super()._stack_grains(grain, mirrored_grain, configuration)
        columns, column_of_atom, column_elements, cell = get_columns_in_cell(grains)
        centres = get_columns_in_cell(self.get_ring_centres(configuration))[0]
        _, sites, bonds, site_of_column, _ = get_network(columns, column_elements, centres, cell)
        bond_length = SymmetricGrainBoundaryLinearAnalyzer.get_bond_length(configuration.stack_components[1].crystal)
        settled = get_settled_sites(sites, bonds, cell, bond_length)
        grains.to_crystal()
        coordinates = np.array(grains.basis.coordinates.values)
        coordinates[:, :2] = (settled / cell)[site_of_column[column_of_atom]] % 1.0
        grains.set_coordinates(coordinates.tolist())
        return grains
