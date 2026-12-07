from enum import Enum
from functools import cached_property
from typing import List, Optional

import numpy as np
from mat3ra.esse.models.core.primitive.axis_3d_names_enum import AxisEnum
from pydantic import model_validator

from ......analyze.interface.grain_boundary import (
    SymmetricGrainBoundaryLinearAnalyzer,
    SymmetricGrainBoundaryLinearRingNetworkAnalyzer,
)
from ......analyze.rings import HEXAGON_SIZE, NUMBER_OF_BOUNDARY_LINES, RingsAnalyzer
from ......build_components.entities.core.two_dimensional.vacuum.configuration import VacuumConfiguration
from ......build_components.entities.reusable.three_dimensional.mirror_stack.builder import MirrorStackBuilder
from ......build_components.entities.reusable.three_dimensional.mirrored_supercell.configuration import (
    MirroredSupercellConfiguration,
)
from ......build_components.entities.reusable.three_dimensional.supercell.configuration import SupercellConfiguration
from ......modify import translate_by_vector, wrap_to_unit_cell
from .builder import SETTLED_BAND_LATTICE_CONSTANTS, SymmetricGrainBoundaryLinearBuilder
from .configuration import SymmetricGrainBoundaryLinearConfiguration

# Slide steps per spacing of lattice sites projected onto the line: lattice sites project onto a line (n,m) at
# multiples of P/(2N), P the period and N = n²+nm+m², so 2 steps reach every projected site and every midpoint.
SLIDE_STEPS_PER_PROJECTED_SITE = 2
# Points this close (Angstrom) to the middle of the cell, short of it, still belong to grain 2: room for rounding.
SECOND_GRAIN_EDGE_TOLERANCE = 1e-6


class GrainBoundaryHomoBondsEnum(str, Enum):
    """
    Where the homo bonds of a two-element layer go: the bonds between like atoms (B–B, N–N in h-BN) that its defect
    rings force.

    "alternating" puts both kinds at each boundary line, "polar" one kind at each.
    """

    alternating = "alternating"
    polar = "polar"


# For each homo-bond placement: the axis grain 2 is mirrored along, and where the grains are cut, in units of the
# spacing of ring-centre rows parallel to the line: through a row (0), and midway between two (0.5).
MIRROR_AXIS_AND_CUTS_BY_HOMO_BONDS = {
    GrainBoundaryHomoBondsEnum.alternating: (AxisEnum.y, (0.0,)),
    GrainBoundaryHomoBondsEnum.polar: (AxisEnum.x, (0.0, 0.5)),
}


class SymmetricGrainBoundaryLinearSlideAnalyzer(SymmetricGrainBoundaryLinearAnalyzer):
    """
    Finds how to stack a layer and its mirror image so that the boundary (n,m)|(m,n) has the requested core.

    core names the defect ring sizes ("5|7", "4|8", ...), in any order and count. homo_bonds "alternating" mirrors
    grain 2 along the line (each line carries both kinds of homo bond), "polar" across it (one kind per line); h-BN
    (4,1), (5,1) keep both kinds at both lines either way. See get_core_matching_slides for the search.
    """

    boundary_vector: List[int]
    core: str = "5|7"
    homo_bonds: GrainBoundaryHomoBondsEnum = GrainBoundaryHomoBondsEnum.alternating
    number_of_periods_across: Optional[int] = None

    @model_validator(mode="after")
    def _resolve_number_of_periods_across(self):
        """
        Raises a ValueError for a boundary vector that names no tilt boundary, or a 5|7 core at 0° tilt; sets
        number_of_periods_across, if not given, to the fewest that leave each grain a row of atoms beyond the settled
        bands.
        """
        n, m = self.boundary_vector
        if n * m == 0 or n + m == 0 or np.gcd(n, m) != 1:
            raise ValueError(f"A boundary vector (n,m) needs n·m·(n+m) ≠ 0 and gcd(n,m) = 1; ({n},{m}) is not one.")
        if n == m and self.core_ring_sizes == {5, 7}:
            raise ValueError(f"A 5|7 core needs n ≠ m: ({n},{m}) is a 0° tilt, which has no dislocations.")
        # A grain lies between two lines, each settling a band SETTLED_BAND_LATTICE_CONSTANTS wide into it; one more
        # row of atoms (row_spacing = cell area / period) stays unsettled and anchors the grain.
        lattice_vectors = np.array(self.layer.lattice.vector_arrays)
        period_across = np.linalg.norm(self.get_supercell_matrix(self.boundary_vector)[0] @ lattice_vectors)
        cell_area = np.linalg.norm(np.cross(lattice_vectors[0], lattice_vectors[1]))
        row_spacing = cell_area / self.get_boundary_period(self.boundary_vector)
        settled_width = NUMBER_OF_BOUNDARY_LINES * SETTLED_BAND_LATTICE_CONSTANTS * self.layer.lattice.a
        fewest_periods = int((settled_width + row_spacing) // period_across) + 1
        self.number_of_periods_across = self.number_of_periods_across or fewest_periods
        return self

    @staticmethod
    def slide_second_grain(points: np.ndarray, slide: float, cell_lengths: np.ndarray) -> np.ndarray:
        """
        The points (Angstrom, rectangular cell) with those of grain 2, the second half of the cell across the line,
        moved along the line by slide × the cell length and wrapped back into the cell.
        """
        slid_points = points.copy()
        middle_of_cell = cell_lengths[0] / NUMBER_OF_BOUNDARY_LINES
        in_second_grain = slid_points[:, 0] >= middle_of_cell - SECOND_GRAIN_EDGE_TOLERANCE
        slid_points[in_second_grain, 1] = (slid_points[in_second_grain, 1] + slide * cell_lengths[1]) % cell_lengths[1]
        return slid_points

    def get_configuration_for_cut_and_slide(
        self, cut: float, slide: float
    ) -> SymmetricGrainBoundaryLinearConfiguration:
        """
        The stack for one cut and slide, both fractions: the layer moved so that a ring centre is at the origin, then
        across the line by cut × the spacing of lattice rows parallel to it; grain 2 its mirror image, slid along the
        line by slide × the period (xy_shift); no vacuum.

        The row spacing is matrix[0] / det(matrix): the supercell's across vector divided by the number of lattice
        cells in the supercell is one cell area / period across.
        """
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
        xy_shift = [slide * self.get_boundary_period(self.boundary_vector), 0.0]
        return SymmetricGrainBoundaryLinearConfiguration(stack_components=stack_components, xy_shift=xy_shift)

    @cached_property
    def core_ring_sizes(self) -> set:
        """
        The ring sizes named by core: {5, 7} for "5|7".
        """
        return {int(size) for size in self.core.split("|")}

    def get_core_matching_slides(self, cut: float) -> List[tuple]:
        """
        The slides of grain 2 along the line that give the requested core, each as ((defect rings, homo bonds, longest
        bond), cut, slide).

        Grain 2 is slid by k·P/(4N), k = 0 ... 4N − 1, P the period and N = n²+nm+m² (SLIDE_STEPS_PER_PROJECTED_SITE).
        Each slide is turned into a ring network (SymmetricGrainBoundaryLinearRingNetworkAnalyzer), and kept if its
        defect rings have exactly the core's sizes, each sharing a bond with one of another size. The stack is built
        once, and grain 2's columns and ring centres are slid within it.
        """
        configuration = self.get_configuration_for_cut_and_slide(cut, 0.0)
        grains = MirrorStackBuilder().get_material(configuration)
        column_positions, _, column_elements, cell_lengths = RingsAnalyzer(material=grains).columns_in_rectangular_cell
        stacked_ring_centres = SymmetricGrainBoundaryLinearBuilder().get_stacked_ring_centres(configuration)
        ring_centres = RingsAnalyzer(material=stacked_ring_centres).columns_in_rectangular_cell[0]
        n, m = self.boundary_vector
        number_of_projected_sites = 2 * (n * n + n * m + m * m)
        number_of_slides = SLIDE_STEPS_PER_PROJECTED_SITE * number_of_projected_sites
        candidates: List[tuple] = []
        for step in range(number_of_slides):
            slide = step / number_of_slides
            network_analyzer = SymmetricGrainBoundaryLinearRingNetworkAnalyzer(
                column_positions=self.slide_second_grain(column_positions, slide, cell_lengths),
                column_elements=column_elements,
                ring_centres=self.slide_second_grain(ring_centres, slide, cell_lengths),
                cell_lengths=cell_lengths,
            )
            score, *_, triangles = network_analyzer.best_network
            ring_sizes = network_analyzer.get_ring_sizes(triangles)
            unpartnered_defect_rings = network_analyzer.get_unpartnered_defect_rings(triangles)
            defect_ring_sizes = ring_sizes[ring_sizes != HEXAGON_SIZE]
            if set(defect_ring_sizes) == self.core_ring_sizes and unpartnered_defect_rings.size == 0:
                candidates.append(((len(defect_ring_sizes), *score), cut, slide))
        return candidates

    @cached_property
    def configuration(self) -> SymmetricGrainBoundaryLinearConfiguration:
        """
        The stack of the best slide over the cuts of homo_bonds: the fewest defect rings (an extra pair is a
        dislocation dipole), then the fewest homo bonds, then the shortest longest bond.
        """
        cuts = MIRROR_AXIS_AND_CUTS_BY_HOMO_BONDS[self.homo_bonds][1]
        candidates = [candidate for cut in cuts for candidate in self.get_core_matching_slides(cut)]
        if not candidates:
            raise ValueError(f"No slide of the boundary vector {self.boundary_vector} gives a {self.core} core.")
        _, cut, slide = min(candidates)
        return self.get_configuration_for_cut_and_slide(cut, slide)
