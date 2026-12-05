from enum import Enum
from functools import cached_property
from typing import List, Optional

import numpy as np
from mat3ra.esse.models.core.primitive.axis_3d_names_enum import AxisEnum
from pydantic import model_validator

from ......analyze.interface.grain_boundary import (
    SymmetricGrainBoundaryLinearAnalyzer,
    SymmetricGrainBoundaryLinearNetworkAnalyzer,
)
from ......analyze.rings import RingsAnalyzer
from ......build_components.entities.core.two_dimensional.vacuum.configuration import VacuumConfiguration
from ......build_components.entities.reusable.three_dimensional.mirror_stack.builder import MirrorStackBuilder
from ......build_components.entities.reusable.three_dimensional.mirrored_supercell.configuration import (
    MirroredSupercellConfiguration,
)
from ......build_components.entities.reusable.three_dimensional.supercell.configuration import SupercellConfiguration
from ......modify import translate_by_vector, wrap_to_unit_cell
from .builder import SymmetricGrainBoundaryLinearBuilder
from .configuration import SymmetricGrainBoundaryLinearConfiguration


class GrainBoundaryHomoBondsEnum(str, Enum):
    alternating = "alternating"
    polar = "polar"


# Cuts in units of the spacing of ring-centre rows: through a row, and midway between two.
MIRROR_AXIS_AND_CUTS_BY_HOMO_BONDS = {
    GrainBoundaryHomoBondsEnum.alternating: (AxisEnum.y, (0.0,)),
    GrainBoundaryHomoBondsEnum.polar: (AxisEnum.x, (0.0, 0.5)),
}


class SymmetricGrainBoundaryLinearSlideAnalyzer(SymmetricGrainBoundaryLinearAnalyzer):
    """
    The configuration of a boundary vector: the layer moved so that a ring centre is at the origin (and, for "polar",
    by the cut), grain 2 slid along the line by k·P/4N. core names the defect ring sizes ("5|7", "4|8", ...), in any
    order and count; of the networks whose defect rings are the core's, each sharing an edge with one of another size,
    the fewest defect rings (an extra pair is a dislocation dipole), then homo bonds, then the smallest longest bond.
    homo_bonds "alternating" mirrors along the line (each line carries both kinds), "polar" across it (one kind per
    line); h-BN (4,1), (5,1) keep both kinds at both lines either way.
    """

    boundary_vector: List[int]
    core: str = "5|7"
    homo_bonds: GrainBoundaryHomoBondsEnum = GrainBoundaryHomoBondsEnum.alternating
    number_of_periods_across: Optional[int] = None

    @model_validator(mode="after")
    def _resolve_number_of_periods_across(self):
        n, m = self.boundary_vector
        if n * m == 0 or n + m == 0 or np.gcd(n, m) != 1:
            raise ValueError(f"A boundary vector (n,m) needs n·m·(n+m) ≠ 0 and gcd(n,m) = 1; ({n},{m}) is not one.")
        if n == m and self.core_ring_sizes == {5, 7}:
            raise ValueError(f"A 5|7 core needs n ≠ m: ({n},{m}) is a 0° tilt, which has no dislocations.")
        # Each grain keeps a row of atoms beyond the settled bands (two lattice constants of each line) to anchor them.
        vectors = np.array(self.layer.lattice.vector_arrays)
        across = np.linalg.norm(self.get_supercell_matrix(self.boundary_vector)[0] @ vectors)
        row_spacing = np.linalg.norm(np.cross(vectors[0], vectors[1])) / self.get_period(self.boundary_vector)
        minimum = int((4 * self.layer.lattice.a + row_spacing) // across) + 1
        self.number_of_periods_across = self.number_of_periods_across or minimum
        return self

    @staticmethod
    def slide_second_grain(points: np.ndarray, slide: float, cell: np.ndarray) -> np.ndarray:
        # Grain 2 is the second half across.
        slid_points = points.copy()
        second_grain = slid_points[:, 0] >= cell[0] / 2 - 1e-6
        slid_points[second_grain, 1] = (slid_points[second_grain, 1] + slide * cell[1]) % cell[1]
        return slid_points

    def get_configuration(self, cut: float, slide: float) -> SymmetricGrainBoundaryLinearConfiguration:
        periods = self.number_of_periods_across  # set by _resolve_number_of_periods_across
        matrix = self.get_supercell_matrix(self.boundary_vector, periods)  # type: ignore[arg-type]
        ring_centre = [*RingsAnalyzer(material=self.layer).ring_centre_layer.basis.coordinates.values[0][:2], 0.0]
        shift = cut * np.array(matrix[0]) / np.linalg.det(matrix) - np.array(ring_centre)
        crystal = wrap_to_unit_cell(translate_by_vector(self.layer, shift.tolist()))
        stack_components = (
            SupercellConfiguration(crystal=crystal, matrix=matrix),
            MirroredSupercellConfiguration(
                crystal=crystal, matrix=matrix, mirror_axis=MIRROR_AXIS_AND_CUTS_BY_HOMO_BONDS[self.homo_bonds][0]
            ),
            VacuumConfiguration(size=0.0, crystal=crystal, direction=AxisEnum.x),
        )
        xy_shift = [slide * self.get_period(self.boundary_vector), 0.0]
        return SymmetricGrainBoundaryLinearConfiguration(stack_components=stack_components, xy_shift=xy_shift)

    @cached_property
    def core_ring_sizes(self) -> set:
        return {int(size) for size in self.core.split("|")}

    def get_candidates(self, cut: float) -> List[tuple]:
        """
        ((defect rings, homo bonds, longest bond), cut, slide) of each slide whose defect rings are the core's. Grain
        2's columns and ring centres are shifted within one stack, which is built once, instead of one stack per slide.
        """
        configuration = self.get_configuration(cut, 0.0)
        grains = MirrorStackBuilder().get_material(configuration)
        columns, _, column_elements, cell = RingsAnalyzer(material=grains).columns_in_cell
        ring_centres = SymmetricGrainBoundaryLinearBuilder().get_ring_centres(configuration)
        centres = RingsAnalyzer(material=ring_centres).columns_in_cell[0]
        n, m = self.boundary_vector
        number_of_slides = 4 * (n * n + n * m + m * m)
        candidates: List[tuple] = []
        for step in range(number_of_slides):
            slide = step / number_of_slides
            network_analyzer = SymmetricGrainBoundaryLinearNetworkAnalyzer(
                columns=self.slide_second_grain(columns, slide, cell),
                column_elements=column_elements,
                centres=self.slide_second_grain(centres, slide, cell),
                cell=cell,
            )
            score, *_, simplices = network_analyzer.network
            ring_sizes = network_analyzer.get_ring_sizes(simplices)
            unpartnered_defect_rings = network_analyzer.get_unpartnered_defect_rings(simplices)
            if set(ring_sizes[ring_sizes != 6]) == self.core_ring_sizes and unpartnered_defect_rings.size == 0:
                candidates.append(((int(np.sum(ring_sizes != 6)), *score), cut, slide))
        return candidates

    @cached_property
    def configuration(self) -> SymmetricGrainBoundaryLinearConfiguration:
        cuts = MIRROR_AXIS_AND_CUTS_BY_HOMO_BONDS[self.homo_bonds][1]
        candidates = [candidate for cut in cuts for candidate in self.get_candidates(cut)]
        if not candidates:
            raise ValueError(f"No slide of the boundary vector {self.boundary_vector} gives a {self.core} core.")
        _, cut, slide = min(candidates)
        return self.get_configuration(cut, slide)
