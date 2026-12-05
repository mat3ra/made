import itertools
from functools import cached_property
from typing import List, Optional, Tuple

import numpy as np
from mat3ra.code.entity import InMemoryEntityPydantic
from mat3ra.esse.models.core.abstract.matrix_3x3 import Matrix3x3Schema
from mat3ra.esse.models.materials_category_components.entities.auxiliary.two_dimensional.supercell_matrix_2d import (
    SupercellMatrix2DSchema,
)
from mat3ra.made.cell.conventional_cell import PRIMITIVE_TO_CONVENTIONAL_CELL_MULTIPLIERS, UNIT_MATRIX
from mat3ra.made.cell.primitive_cell import PRIMITIVE_CELLS
from mat3ra.made.material import Material
from mat3ra.made.tools.build.pristine_structures.two_dimensional.slab.configuration import SlabConfiguration
from pydantic import BaseModel, ConfigDict, model_validator
from scipy.optimize import linear_sum_assignment
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import shortest_path
from scipy.spatial import Delaunay, cKDTree

from ..rings import HOME_BLOCK, RingsAnalyzer
from ..utils import IMAGE_SHIFTS, get_in_plane_periodic_images
from .utils.holders import MatchedSubstrateFilmConfigurationHolder
from .zsl import ZSLInterfaceAnalyzer

SAME_CIRCLE_TOLERANCE = 1e-3


class GrainBoundaryPlanarMatchHolder(InMemoryEntityPydantic):
    match_id: int
    substrate_transformation_matrix: SupercellMatrix2DSchema
    film_transformation_matrix: SupercellMatrix2DSchema
    match_area: float
    strain_transformation_matrix: Matrix3x3Schema
    total_strain_percentage: float


class GrainBoundaryPlanarAnalyzer(ZSLInterfaceAnalyzer):
    """
    Analyzer for creating grain boundaries between two orientations of the same material.

    Uses ZSL to find matching supercells between two phases with different
    orientations, then stacks them in x/y direction to create a grain boundary configuration.
    """

    phase_1_material: Material
    phase_2_material: Material
    phase_1_miller_indices: Tuple[int, int, int]
    phase_2_miller_indices: Tuple[int, int, int]
    phase_1_thickness: int = 1
    phase_2_thickness: int = 1

    @model_validator(mode="before")
    @classmethod
    def _setup_slab_configurations(cls, values):
        # we need to create slab configurations for both phases for InterfaceAnalyzer to use
        values["substrate_slab_configuration"] = SlabConfiguration.from_parameters(
            material_or_dict=values["phase_1_material"],
            miller_indices=values["phase_1_miller_indices"],
            number_of_layers=values.get("phase_1_thickness", 1),
            vacuum=0.0,
        )
        values["film_slab_configuration"] = SlabConfiguration.from_parameters(
            material_or_dict=values["phase_2_material"],
            miller_indices=values["phase_2_miller_indices"],
            number_of_layers=values.get("phase_2_thickness", 1),
            vacuum=0.0,
        )
        return values

    @property
    def grain_boundary_match_holders(self) -> List[GrainBoundaryPlanarMatchHolder]:
        zsl_matches = self.zsl_match_holders
        match_holders = []

        for idx, zsl_match in enumerate(zsl_matches):
            match_holder = GrainBoundaryPlanarMatchHolder(
                match_id=idx,
                substrate_transformation_matrix=zsl_match.substrate_supercell_matrix,
                film_transformation_matrix=zsl_match.film_supercell_matrix,
                match_area=zsl_match.match_area,
                strain_transformation_matrix=zsl_match.strain_transformation_matrix,
                total_strain_percentage=zsl_match.total_strain_percentage,
            )
            match_holders.append(match_holder)

        return match_holders

    def get_grain_boundary_configuration_by_match_id(self, match_id: int) -> MatchedSubstrateFilmConfigurationHolder:
        return self.get_strained_configuration_by_match_id(match_id)

    def get_grain_boundary_configurations(self) -> List[MatchedSubstrateFilmConfigurationHolder]:
        return self.get_strained_configurations()


class SymmetricGrainBoundaryMatchHolder(InMemoryEntityPydantic):
    match_id: int
    boundary: List[int]
    sigma: int
    angle: float


class SymmetricGrainBoundaryPlanarAnalyzer(InMemoryEntityPydantic):
    """
    Symmetric tilt grain boundary planes (hkl) about an axis [uvw] of a cubic crystal, in its conventional cubic cell.
    Tilt angle θ = 2·∠(normal, r), r the shortest lattice direction ⟂ axis closest to the normal; Σ = h²+k²+l² halved
    until odd. match_holders: the planes containing rotation_axis, |h|, |k|, |l| ≤ max_index, within angle_tolerance of
    target_angle (degrees), smallest Σ first.
    """

    crystal: Material
    rotation_axis: Optional[List[int]] = None
    target_angle: Optional[float] = None
    angle_tolerance: float = 0.1
    max_index: int = 5

    @model_validator(mode="after")
    def _refuse_non_cubic(self):
        if self.crystal.lattice.type_value not in ("CUB", "FCC", "BCC"):
            raise ValueError(f"A symmetric planar grain boundary needs a cubic crystal; {self.crystal.name} is not.")
        return self

    @cached_property
    def directions(self) -> np.ndarray:
        # Nearest zero first (0, 1, -1, 2, ...): of equally short directions the plainest comes first.
        steps = sorted(range(-self.max_index, self.max_index + 1), key=lambda step: (abs(step), step < 0))
        return np.array([direction for direction in itertools.product(steps, repeat=3) if any(direction)])

    @cached_property
    def conventional_cell_multiplier(self) -> List[List[int]]:
        lattice = self.crystal.lattice
        primitive_cell = PRIMITIVE_CELLS[lattice.type_value](lattice.conventional_lattice_parameters)
        primitive_shaped = lattice.is_rotation_of(primitive_cell)
        return PRIMITIVE_TO_CONVENTIONAL_CELL_MULTIPLIERS[lattice.type_value] if primitive_shaped else UNIT_MATRIX

    def get_lattice_vector(self, direction: List[int]) -> np.ndarray:
        """
        The shortest lattice vector along a direction of the conventional cell, in the crystal's own cell: in FCC and
        BCC a conventional [uvw] can be twice a lattice vector, which would double the supercell.
        """
        steps = np.array(direction) @ self.conventional_cell_multiplier
        return steps // np.gcd.reduce(steps)

    def get_in_plane_axis(self, boundary_plane: List[int]) -> np.ndarray:
        in_plane = self.directions[self.directions @ boundary_plane == 0]
        vectors = [self.get_lattice_vector(direction) @ self.crystal.lattice.vector_arrays for direction in in_plane]
        return in_plane[np.argmin(np.round(np.linalg.norm(vectors, axis=1), 4))]

    def get_supercell_matrix(self, boundary_plane: List[int], number_of_periods_across: int = 1) -> List[List[int]]:
        rotation_axis = self.rotation_axis or self.get_in_plane_axis(boundary_plane).tolist()
        directions = [boundary_plane, rotation_axis, np.cross(boundary_plane, rotation_axis).tolist()]
        rows = [self.get_lattice_vector(direction) for direction in directions]
        return [(rows[0] * number_of_periods_across).tolist(), rows[1].tolist(), rows[2].tolist()]

    @staticmethod
    def get_sigma(boundary_plane: List[int]) -> int:
        sigma = int(np.dot(boundary_plane, boundary_plane))
        while sigma % 2 == 0:
            sigma //= 2
        return sigma

    def get_tilt_angle(self, boundary_plane: List[int], rotation_axis: List[int]) -> float:
        """
        Measured from the shortest index direction ⟂ axis ([100] about [001], [001] about [1-10]), not from the
        shortest lattice vector (½[110] about [1-10] in FCC): this is the convention of Tschopp's tables.
        """
        perpendicular = self.directions[self.directions @ rotation_axis == 0]
        lengths_squared = (perpendicular**2).sum(axis=1)
        shortest = perpendicular[lengths_squared == lengths_squared.min()]
        cosines = np.abs(shortest @ boundary_plane) / np.linalg.norm(shortest, axis=1) / np.linalg.norm(boundary_plane)
        return float(2 * np.degrees(np.arccos(min(cosines.max(), 1.0))))

    @cached_property
    def match_holders(self) -> List[SymmetricGrainBoundaryMatchHolder]:
        if self.rotation_axis is None or self.target_angle is None:
            raise ValueError("match_holders needs rotation_axis and target_angle.")
        planes = [
            plane
            for plane in self.directions
            if plane @ self.rotation_axis == 0 and np.gcd.reduce(plane) == 1 and plane[np.flatnonzero(plane)[0]] > 0
        ]
        matches = [
            dict(boundary=plane.tolist(), sigma=self.get_sigma(plane), angle=angle)
            for plane, angle in zip(planes, [self.get_tilt_angle(plane, self.rotation_axis) for plane in planes])
            if abs(angle - self.target_angle) <= self.angle_tolerance
        ]
        # Of equal Σ, the larger indices first: (310) before (130).
        matches.sort(key=lambda match: (match["sigma"], [-index for index in match["boundary"]]))
        return [SymmetricGrainBoundaryMatchHolder(match_id=match_id, **match) for match_id, match in enumerate(matches)]


class SymmetricGrainBoundaryLinearAnalyzer(InMemoryEntityPydantic):
    """
    Symmetric tilt grain boundary lines (n,m)|(m,n) of a hexagonal layer, (n,m) in the chiral basis (a, a + b at 60°).
    cos θ = (n²+4nm+m²) / 2N, period a√N, Σ = N (divided by 3 if divisible), N = n²+nm+m². θ counts the lattice, not
    the species: h-BN (3,1) is 32.20°. match_holders: the (n,m), 0 < m < n ≤ max_index, within angle_tolerance of
    target_angle (degrees), smallest Σ first.
    """

    layer: Material
    target_angle: Optional[float] = None
    angle_tolerance: float = 0.1
    max_index: int = 5

    @model_validator(mode="after")
    def _refuse_non_hexagonal(self):
        # One honeycomb seen from above: two columns of one element each, which a bulk stack of layers is not.
        column_elements = set(
            zip(RingsAnalyzer(material=self.layer).columns[1].tolist(), self.layer.basis.elements.values)
        )
        if self.layer.lattice.type_value != "HEX" or len(column_elements) != 2:
            raise ValueError(f"A symmetric linear grain boundary needs a hexagonal layer; {self.layer.name} is not.")
        return self

    @staticmethod
    def get_angle(boundary_vector: List[int]) -> float:
        n, m = boundary_vector
        return float(np.degrees(np.arccos((n * n + 4 * n * m + m * m) / (2 * (n * n + n * m + m * m)))))

    @staticmethod
    def get_sigma(boundary_vector: List[int]) -> int:
        n, m = boundary_vector
        sigma = n * n + n * m + m * m
        return sigma // 3 if sigma % 3 == 0 else sigma

    @staticmethod
    def get_bond_length(layer: Material) -> float:
        return float(layer.lattice.a / np.sqrt(3))

    def get_period(self, boundary_vector: List[int]) -> float:
        n, m = boundary_vector
        return float(self.layer.lattice.a * np.sqrt(n * n + n * m + m * m))

    def get_supercell_matrix(self, boundary_vector: List[int], number_of_periods_across: int = 1) -> List[List[int]]:
        vectors = np.array(self.layer.lattice.vector_arrays)[:2, :2]
        chiral_basis = np.array([[1, 0], [0, 1]] if vectors[0] @ vectors[1] > 0 else [[1, 0], [1, 1]])
        n, m = boundary_vector
        along = np.array([n, m]) @ chiral_basis
        across = np.array([n + 2 * m, -2 * n - m]) // np.gcd(n + 2 * m, 2 * n + m) @ chiral_basis
        across *= number_of_periods_across * int(np.sign(np.linalg.det([across, along])))
        return [[*across.tolist(), 0], [*along.tolist(), 0], [0, 0, 1]]

    @cached_property
    def match_holders(self) -> List[SymmetricGrainBoundaryMatchHolder]:
        if self.target_angle is None:
            raise ValueError("match_holders needs target_angle.")
        vectors = [[n, m] for n in range(1, self.max_index + 1) for m in range(1, n) if np.gcd(n, m) == 1]
        matches = [
            vector for vector in vectors if abs(self.get_angle(vector) - self.target_angle) <= self.angle_tolerance
        ]
        matches.sort(key=self.get_sigma)
        return [
            SymmetricGrainBoundaryMatchHolder(
                match_id=match_id, boundary=vector, sigma=self.get_sigma(vector), angle=self.get_angle(vector)
            )
            for match_id, vector in enumerate(matches)
        ]


class SymmetricGrainBoundaryLinearNetworkAnalyzer(BaseModel):
    """
    The ring network of a stack of a layer and its mirror image, in the rectangular cell's frame: the sites are the
    centroids of the Delaunay triangles of the stacked ring centres, and each column of atoms is assigned its own site.
    """

    model_config = ConfigDict(arbitrary_types_allowed=True)

    columns: np.ndarray
    column_elements: np.ndarray
    centres: np.ndarray
    cell: np.ndarray

    def get_home_triangles(self, simplices: np.ndarray) -> np.ndarray:
        # Each triangle once: the copy whose lowest-numbered centre lies in the home cell.
        number_of_centres = len(self.centres)
        lowest = simplices[np.arange(len(simplices)), np.argmin(simplices % number_of_centres, axis=1)]
        return lowest // number_of_centres == HOME_BLOCK

    def get_ring_sizes(self, simplices: np.ndarray) -> np.ndarray:
        home_corners = simplices[self.get_home_triangles(simplices)].ravel() % len(self.centres)
        return np.bincount(home_corners, minlength=len(self.centres))

    def get_unpartnered_defect_rings(self, simplices: np.ndarray) -> np.ndarray:
        """Defect rings sharing no edge with a defect ring of another size: "5|7" names a 5 and a 7 sharing an edge."""
        ring_sizes = self.get_ring_sizes(simplices)
        home_simplices = simplices[self.get_home_triangles(simplices)]
        edges = (home_simplices[:, [[0, 1], [1, 2], [2, 0]]] % len(self.centres)).reshape(-1, 2)
        edges = np.vstack([edges, edges[:, ::-1]])
        first, second = ring_sizes[edges].T
        partnered = edges[(first != 6) & (second != 6) & (first != second), 0]
        return np.setdiff1d(np.flatnonzero(ring_sizes != 6), partnered)

    def get_diagonal(self, corners: List[int]) -> tuple:
        # (centre, centre, cell shift between them): the same in every periodic copy.
        images, centres = np.divmod(corners, len(self.centres))
        first, second = sorted(range(2), key=lambda index: (centres[index], tuple(IMAGE_SHIFTS[images[index]])))
        shift = tuple(IMAGE_SHIFTS[images[second]] - IMAGE_SHIFTS[images[first]])
        return int(centres[first]), int(centres[second]), shift

    def get_shared_circles(self, points: np.ndarray, triangulation: Delaunay) -> List[tuple]:
        """
        Pairs of neighbouring triangles whose four centres lie on one circle, keyed by their two possible diagonals,
        each circle once if a periodic copy touches the home cell. Delaunay picks either diagonal there arbitrarily, and
        the pick decides the rings (5|7 against 4|8), so these are the choices the builder makes itself.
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
            current = self.get_diagonal(shared)
            diagonals = tuple(sorted((current, self.get_diagonal(opposite))))
            circles.setdefault(diagonals, []).append((first, second, shared, opposite, current))
        return [
            (diagonals, copies)
            for diagonals, copies in circles.items()
            if any(HOME_BLOCK in simplices[[first, second]] // len(self.centres) for first, second, *_ in copies)
        ]

    @staticmethod
    def get_resolved_simplices(simplices: np.ndarray, circles: List[tuple], picks: np.ndarray) -> np.ndarray:
        resolved = simplices.copy()
        for (diagonals, copies), pick in zip(circles, picks):
            for first, second, shared, opposite, current in copies:
                if current != diagonals[pick]:
                    resolved[first], resolved[second] = [*opposite, shared[0]], [*opposite, shared[1]]
        return resolved

    def get_line_picks(
        self, simplices: np.ndarray, circles: List[tuple], on_line: np.ndarray, centres_on_line: np.ndarray
    ) -> List[np.ndarray]:
        """
        The diagonal picks at one line's shared circles with the fewest odd, then defect, rings at that line: the 4|8
        core where one exists, so that a rebuild from xy_shift alone finds it again. Each line is tried by itself, since
        trying both together costs 2 to the power of all their circles.
        """
        scored = []
        for choice in itertools.product((0, 1), repeat=int(on_line.sum())):
            picks = np.zeros(len(circles), dtype=int)
            picks[on_line] = choice
            resolved = self.get_resolved_simplices(simplices, circles, picks)
            ring_sizes = self.get_ring_sizes(resolved)[centres_on_line]
            scored.append(((int(np.sum(ring_sizes % 2)), int(np.sum(ring_sizes != 6))), picks))
        fewest = min(score for score, _ in scored)
        return [picks for score, picks in scored if score == fewest]

    @cached_property
    def triangulations(self) -> Tuple[np.ndarray, List[np.ndarray]]:
        """
        The triangulations of the ring centres and their periodic images: one per combination of the two lines' best
        picks, since picks that tie on rings can still differ in homo bonds, which only the network score sees.
        """
        points = get_in_plane_periodic_images(self.centres, np.diag(self.cell))
        triangulation = Delaunay(points)
        circles = self.get_shared_circles(points, triangulation)
        line_of_centre = np.round(self.centres[:, 0] / self.cell[0] * 2).astype(int) % 2
        line_of_circle = np.array([line_of_centre[diagonals[0][0]] for diagonals, _ in circles], dtype=int)
        picks_by_line = [
            self.get_line_picks(triangulation.simplices, circles, line_of_circle == line, line_of_centre == line)
            for line in (0, 1)
        ]
        resolutions = [first + second for first, second in itertools.product(*picks_by_line)]
        return points, [self.get_resolved_simplices(triangulation.simplices, circles, picks) for picks in resolutions]

    def get_sites_and_bonds(self, points: np.ndarray, simplices: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
        cell = self.cell
        home = self.get_home_triangles(simplices)
        centroids = points[simplices].mean(axis=1)
        sites = centroids[home]
        site_of_triangle = cKDTree(np.mod(sites, cell) % cell, boxsize=cell).query(np.mod(centroids, cell) % cell)[1]
        edges = np.sort(simplices[:, [[0, 1], [1, 2], [2, 0]]].reshape(-1, 2), axis=1)
        order = np.lexsort((edges[:, 1], edges[:, 0]))
        shared = np.flatnonzero(np.all(edges[order[1:]] == edges[order[:-1]], axis=1))
        triangle_pairs = np.column_stack([order[shared], order[shared + 1]]) // 3
        triangle_pairs = triangle_pairs[home[triangle_pairs].any(axis=1)]
        return sites, np.unique(np.sort(site_of_triangle[triangle_pairs], axis=1), axis=0)

    @staticmethod
    def get_bond_vectors(sites: np.ndarray, pairs: np.ndarray, cell: np.ndarray) -> np.ndarray:
        separations = sites[pairs[:, 0]] - sites[pairs[:, 1]]
        return separations - cell * np.round(separations / cell)

    def get_site_of_column(self, sites: np.ndarray, bonds: np.ndarray) -> np.ndarray:
        """
        Each column on its own site, at the least total distance. On a two-colourable network (the 4|8 core) each
        element keeps one colour, because nearest sites alone put like atoms together; the colours are flipped to the
        orientation most columns already sit on, so atoms move the least. Otherwise all colours are 0 and the distances
        alone decide.
        """
        column_elements = self.column_elements
        separations = self.columns[:, None, :] - sites[None, :, :]
        distances = np.linalg.norm(separations - self.cell * np.round(separations / self.cell), axis=2)
        graph = coo_matrix((np.ones(len(bonds)), (bonds[:, 0], bonds[:, 1])), shape=(len(sites), len(sites)))
        colours = shortest_path(graph, directed=False, unweighted=True, indices=0).astype(int) % 2
        colours *= int(not np.any(colours[bonds[:, 0]] == colours[bonds[:, 1]]))
        colours ^= int(np.mean(column_elements[np.argmin(distances, axis=0)] != colours) > 0.5)
        return linear_sum_assignment(distances + distances.sum() * (column_elements[:, None] != colours[None, :]))[1]

    @cached_property
    def network(self) -> tuple:
        """
        ((homo bonds, longest bond), sites, bonds, site of each column, simplices) of the triangulation with the lowest
        score: the fewest homo bonds (B–B, N–N cost energy), then the least strained (the shortest longest bond).
        """
        points, triangulations = self.triangulations
        networks = []
        for simplices in triangulations:
            sites, bonds = self.get_sites_and_bonds(points, simplices)
            site_of_column = self.get_site_of_column(sites, bonds)
            site_elements = np.empty(len(sites), dtype=int)
            site_elements[site_of_column] = self.column_elements
            homo_bonds = int(np.sum(site_elements[bonds[:, 0]] == site_elements[bonds[:, 1]]))
            longest_bond = float(np.linalg.norm(self.get_bond_vectors(sites, bonds, self.cell), axis=1).max())
            networks.append(((homo_bonds, longest_bond), sites, bonds, site_of_column, simplices))
        return min(networks, key=lambda network: network[0])
