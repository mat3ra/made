import numpy as np
from mat3ra.made.material import Material
from scipy.optimize import least_squares

from ......analyze.interface.grain_boundary import (
    SymmetricGrainBoundaryLinearAnalyzer,
    SymmetricGrainBoundaryLinearNetworkAnalyzer,
)
from ......analyze.rings import RingsAnalyzer
from ......build_components import MaterialWithBuildMetadata
from ......build_components.entities.reusable.three_dimensional.mirror_stack.builder import MirrorStackBuilder
from ......operations.core.unary import mirror, supercell
from ......utils import unwrap
from .configuration import SymmetricGrainBoundaryLinearConfiguration

# Second neighbours, at √3 × bond length, keep non-bonded atoms apart; bonds count in full.
# The largest weight that passes every 4|8 row; 0.25 fails (6,1).
SECOND_NEIGHBOR_WEIGHT = 0.2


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

    @staticmethod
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
        bond_vectors = SymmetricGrainBoundaryLinearNetworkAnalyzer.get_bond_vectors(sites, pairs, cell)
        return weights * (np.linalg.norm(bond_vectors, axis=1) - targets)

    def get_settled_sites(
        self, sites: np.ndarray, bonds: np.ndarray, cell: np.ndarray, bond_length: float
    ) -> np.ndarray:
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
        moved = least_squares(self.get_distance_deviations, sites[moving].ravel(), args=arguments).x
        settled[moving] = moved.reshape(-1, 2)
        return settled

    def get_ring_centres(self, configuration: SymmetricGrainBoundaryLinearConfiguration) -> MaterialWithBuildMetadata:
        grain_configuration = configuration.stack_components[1]
        ring_centre_layer = RingsAnalyzer(material=grain_configuration.crystal).ring_centre_layer
        centres = supercell(ring_centre_layer, unwrap(grain_configuration.matrix))
        return super()._stack_grains(centres, mirror(centres, grain_configuration.mirror_axis), configuration)

    def _stack_grains(
        self, grain: Material, mirrored_grain: Material, configuration: SymmetricGrainBoundaryLinearConfiguration
    ) -> MaterialWithBuildMetadata:
        grains = super()._stack_grains(grain, mirrored_grain, configuration)
        columns, column_of_atom, column_elements, cell = RingsAnalyzer(material=grains).columns_in_cell
        centres = RingsAnalyzer(material=self.get_ring_centres(configuration)).columns_in_cell[0]
        network_analyzer = SymmetricGrainBoundaryLinearNetworkAnalyzer(
            columns=columns, column_elements=column_elements, centres=centres, cell=cell
        )
        _, sites, bonds, site_of_column, _ = network_analyzer.network
        bond_length = SymmetricGrainBoundaryLinearAnalyzer.get_bond_length(configuration.stack_components[1].crystal)
        settled = self.get_settled_sites(sites, bonds, cell, bond_length)
        grains.to_crystal()
        coordinates = np.array(grains.basis.coordinates.values)
        coordinates[:, :2] = (settled / cell)[site_of_column[column_of_atom]] % 1.0
        grains.set_coordinates(coordinates.tolist())
        return grains
