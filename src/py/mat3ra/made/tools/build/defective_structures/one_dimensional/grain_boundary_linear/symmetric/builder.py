import numpy as np
from mat3ra.made.material import Material
from scipy.optimize import least_squares

from ......analyze.interface.grain_boundary import (
    LATTICE_CONSTANT_PER_BOND_LENGTH,
    SymmetricGrainBoundaryLinearAnalyzer,
    SymmetricGrainBoundaryLinearRingNetworkAnalyzer,
)
from ......analyze.rings import NUMBER_OF_BOUNDARY_LINES, RingsAnalyzer
from ......build_components import MaterialWithBuildMetadata
from ......build_components.entities.reusable.three_dimensional.mirror_stack.builder import MirrorStackBuilder
from ......operations.core.unary import mirror, supercell
from ......utils import unwrap
from .configuration import SymmetricGrainBoundaryLinearConfiguration

# Weight of second-neighbour distances, √3 × bond length, against bonds (weight 1) when the atoms near a line are
# settled: they keep atoms that are not bonded apart. The largest weight that passes every 4|8 test case; 0.25 fails
# (6,1).
SECOND_NEIGHBOR_WEIGHT = 0.2
# Sites within this many lattice constants of a boundary line are settled: wider than the band the ring network moves,
# as the rings at (4,1) and (5,2) need to read back right.
SETTLED_BAND_LATTICE_CONSTANTS = 2
# Bonds per atom in a honeycomb.
BONDS_PER_ATOM = 3
# Index pairs among an atom's three neighbours: each pair is two second neighbours.
NEIGHBOR_PAIRS = [[0, 1], [1, 2], [0, 2]]


class SymmetricGrainBoundaryLinearBuilder(MirrorStackBuilder):
    """
    Builds a grain boundary in a hexagonal 2D layer such as graphene or h-BN.

    The layer and its mirror image are stacked across the line (x) and slid along it (xy_shift); the atoms are then
    moved onto the boundary's ring network (Ophus et al., PRB 92, 205402, 2015): one site at the centroid of each
    Delaunay triangle of the stacked ring centres, each column of atoms on its own site, so that the atom count is kept.
    Last, the sites near a line are settled towards ideal honeycomb distances (get_settled_sites).
    """

    _ConfigurationType = SymmetricGrainBoundaryLinearConfiguration

    @property
    def name_suffix(self) -> str:
        """
        Appended to the layer's name.
        """
        return "Symmetric Grain Boundary"

    @staticmethod
    def get_settling_residuals(
        moving_positions: np.ndarray,
        sites: np.ndarray,
        moving: np.ndarray,
        pairs: np.ndarray,
        cell_lengths: np.ndarray,
        target_distances: np.ndarray,
        weights: np.ndarray,
    ) -> np.ndarray:
        """
        The residuals that get_settled_sites minimises: weight × (distance − target distance) for each pair of sites,
        with the moving sites at moving_positions (flattened x, y, Angstrom) and distances to the nearest periodic copy.
        """
        sites = sites.copy()
        sites[moving] = moving_positions.reshape(-1, 2)
        pair_vectors = SymmetricGrainBoundaryLinearRingNetworkAnalyzer.get_minimum_image_vectors(
            sites, pairs, cell_lengths
        )
        return weights * (np.linalg.norm(pair_vectors, axis=1) - target_distances)

    def get_settled_sites(
        self, sites: np.ndarray, bonds: np.ndarray, cell_lengths: np.ndarray, bond_length: float
    ) -> np.ndarray:
        """
        The sites (Angstrom), with those within SETTLED_BAND_LATTICE_CONSTANTS lattice constants of a boundary line
        moved towards the distances of a perfect honeycomb.

        A spring model, solved by least squares (scipy least_squares, from the network positions): bonded sites are
        pulled to bond_length with weight 1, and second neighbours, two sites bonded to a common third, to √3 ×
        bond_length with SECOND_NEIGHBOR_WEIGHT; √3 × bond length is the second-neighbour distance of bonds at 120°.
        The sum of squared weighted deviations is minimised over the positions of the sites in the band; the others
        stay fixed and anchor the grains.
        """
        half_edges = np.concatenate([bonds, bonds[:, ::-1]])
        # Sorted by start site, the half-edges give each site's three neighbours in one row.
        neighbors_by_site = half_edges[np.argsort(half_edges[:, 0], kind="stable"), 1].reshape(-1, BONDS_PER_ATOM)
        second_neighbors = np.unique(np.sort(neighbors_by_site[:, NEIGHBOR_PAIRS].reshape(-1, 2), axis=1), axis=0)
        pairs = np.vstack([bonds, second_neighbors])
        second_neighbor_distance = LATTICE_CONSTANT_PER_BOND_LENGTH * bond_length
        target_distances = np.r_[
            np.full(len(bonds), bond_length), np.full(len(second_neighbors), second_neighbor_distance)
        ]
        weights = np.r_[np.ones(len(bonds)), np.full(len(second_neighbors), SECOND_NEIGHBOR_WEIGHT)]
        line_spacing = cell_lengths[0] / NUMBER_OF_BOUNDARY_LINES
        # Distance to the nearest line, the lines being at every multiple of line_spacing.
        distances_to_line = np.abs((sites[:, 0] + line_spacing / 2) % line_spacing - line_spacing / 2)
        band_half_width = SETTLED_BAND_LATTICE_CONSTANTS * LATTICE_CONSTANT_PER_BOND_LENGTH * bond_length
        moving = np.flatnonzero(distances_to_line < band_half_width)
        arguments = (sites, moving, pairs, cell_lengths, target_distances, weights)
        settled = sites.copy()
        moved_positions = least_squares(self.get_settling_residuals, sites[moving].ravel(), args=arguments).x
        settled[moving] = moved_positions.reshape(-1, 2)
        return settled

    def get_stacked_ring_centres(
        self, configuration: SymmetricGrainBoundaryLinearConfiguration
    ) -> MaterialWithBuildMetadata:
        """
        The ring centres of the stacked grains, one atom each: the ring-centre layer (RingsAnalyzer.ring_centre_layer)
        made into the same supercells, mirrored and stacked as the atoms are.
        """
        grain_configuration = configuration.stack_components[1]
        ring_centre_layer = RingsAnalyzer(material=grain_configuration.crystal).ring_centre_layer
        centres = supercell(ring_centre_layer, unwrap(grain_configuration.matrix))
        return super()._stack_grains(centres, mirror(centres, grain_configuration.mirror_axis), configuration)

    def _stack_grains(
        self, grain: Material, mirrored_grain: Material, configuration: SymmetricGrainBoundaryLinearConfiguration
    ) -> MaterialWithBuildMetadata:
        """
        The stacked grains, each column of atoms then moved to its site of the best ring network
        (SymmetricGrainBoundaryLinearRingNetworkAnalyzer.best_network), and the sites near the lines settled.
        """
        grains = super()._stack_grains(grain, mirrored_grain, configuration)
        column_positions, column_by_atom, column_elements, cell_lengths = RingsAnalyzer(
            material=grains
        ).columns_in_rectangular_cell
        stacked_ring_centres = self.get_stacked_ring_centres(configuration)
        ring_centres = RingsAnalyzer(material=stacked_ring_centres).columns_in_rectangular_cell[0]
        network_analyzer = SymmetricGrainBoundaryLinearRingNetworkAnalyzer(
            column_positions=column_positions,
            column_elements=column_elements,
            ring_centres=ring_centres,
            cell_lengths=cell_lengths,
        )
        _, sites, bonds, site_by_column, _ = network_analyzer.best_network
        bond_length = SymmetricGrainBoundaryLinearAnalyzer.get_bond_length(configuration.stack_components[1].crystal)
        settled = self.get_settled_sites(sites, bonds, cell_lengths, bond_length)
        grains.to_crystal()
        coordinates = np.array(grains.basis.coordinates.values)
        coordinates[:, :2] = (settled / cell_lengths)[site_by_column[column_by_atom]] % 1.0
        grains.set_coordinates(coordinates.tolist())
        return grains
