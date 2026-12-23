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
from pydantic import model_validator

from .utils.holders import MatchedSubstrateFilmConfigurationHolder
from .zsl import ZSLInterfaceAnalyzer

# Crystal lattice types whose conventional cell is cubic.
CUBIC_LATTICE_TYPES = ("CUB", "FCC", "BCC")
# How close, in degrees, a boundary's tilt angle must be to target_angle to count as a match.
DEFAULT_ANGLE_TOLERANCE = 0.1
# Largest index searched for boundary planes (hkl) and boundary vectors (n,m); the planar search grows as its cube.
DEFAULT_MAX_INDEX = 5
# Decimals to which lengths of lattice vectors and bonds (Angstrom) are compared, so that equal lengths tie.
LENGTH_DECIMALS = 4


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
    """
    One boundary an analyzer found for a target angle: its place in the list, the boundary ((n,m) line of a layer or
    (hkl) plane of a crystal), its Σ (one in Σ lattice sites is shared by both grains) and the tilt angle in degrees.
    """

    match_id: int
    boundary: List[int]
    sigma: int
    angle: float


class SymmetricGrainBoundaryPlanarAnalyzer(InMemoryEntityPydantic):
    """
    Finds symmetric tilt grain boundaries of a cubic crystal, such as Cu Σ5 (310)[001]: grain 2 is the mirror image of
    grain 1 across the boundary plane (hkl), which contains the tilt axis [uvw].

    Indices are in the conventional cubic cell, where the normal of plane (hkl) is direction [hkl]. match_holders lists
    the planes that contain rotation_axis, with |h|, |k|, |l| ≤ max_index and a tilt angle within angle_tolerance of
    target_angle (degrees), smallest Σ first.
    """

    crystal: Material
    rotation_axis: Optional[List[int]] = None
    target_angle: Optional[float] = None
    angle_tolerance: float = DEFAULT_ANGLE_TOLERANCE
    max_index: int = DEFAULT_MAX_INDEX

    @model_validator(mode="after")
    def _refuse_non_cubic(self):
        """
        Raises a ValueError unless the crystal's lattice is cubic.
        """
        if self.crystal.lattice.type_value not in CUBIC_LATTICE_TYPES:
            raise ValueError(f"A symmetric planar grain boundary needs a cubic crystal; {self.crystal.name} is not.")
        return self

    @cached_property
    def candidate_directions(self) -> np.ndarray:
        """
        Every direction [uvw] other than [000] with |u|, |v|, |w| ≤ max_index: the candidates for planes and axes.

        Indices run nearest zero first (0, 1, -1, 2, ...), so that of equally short directions the plainest comes first.
        """
        index_values = sorted(range(-self.max_index, self.max_index + 1), key=lambda index: (abs(index), index < 0))
        return np.array([direction for direction in itertools.product(index_values, repeat=3) if any(direction)])

    @cached_property
    def conventional_to_crystal_cell_matrix(self) -> List[List[int]]:
        """
        The matrix that turns a direction in conventional-cell indices into the crystal's own lattice vectors (row
        vector times matrix): the FCC or BCC one if the crystal is given in its primitive cell, else the identity.
        """
        lattice = self.crystal.lattice
        primitive_cell = PRIMITIVE_CELLS[lattice.type_value](lattice.conventional_lattice_parameters)
        given_in_primitive_cell = lattice.is_rotation_of(primitive_cell)
        if given_in_primitive_cell:
            return PRIMITIVE_TO_CONVENTIONAL_CELL_MULTIPLIERS[lattice.type_value]
        return UNIT_MATRIX

    def get_shortest_lattice_vector(self, direction: List[int]) -> np.ndarray:
        """
        The shortest lattice vector along a conventional-cell direction [uvw], in the crystal's own lattice vectors.

        The direction is converted to the crystal's cell and divided by the greatest common divisor of its components:
        in FCC and BCC a conventional [uvw] can be twice a lattice vector, which would double the supercell.
        """
        components = np.array(direction) @ self.conventional_to_crystal_cell_matrix
        return components // np.gcd.reduce(components)

    def get_shortest_in_plane_direction(self, boundary_plane: List[int]) -> np.ndarray:
        """
        The direction [uvw] in the boundary plane (u·h + v·k + w·l = 0) whose lattice vector is shortest, in Angstrom:
        the tilt axis when none is given.
        """
        in_plane_directions = self.candidate_directions[self.candidate_directions @ boundary_plane == 0]
        cartesian_vectors = [
            self.get_shortest_lattice_vector(direction) @ self.crystal.lattice.vector_arrays
            for direction in in_plane_directions
        ]
        return in_plane_directions[np.argmin(np.round(np.linalg.norm(cartesian_vectors, axis=1), LENGTH_DECIMALS))]

    def get_supercell_matrix(self, boundary_plane: List[int], number_of_periods_across: int = 1) -> List[List[int]]:
        """
        The supercell of one grain, rows in the crystal's lattice vectors, each the shortest lattice vector along: x the
        plane normal [hkl], repeated number_of_periods_across times; y the tilt axis; z the normal × the axis, the third
        direction in the plane.

        A tilt axis outside the plane raises a ValueError.
        """
        rotation_axis = self.rotation_axis or self.get_shortest_in_plane_direction(boundary_plane).tolist()
        if np.dot(boundary_plane, rotation_axis) != 0:
            raise ValueError(f"The rotation axis {rotation_axis} does not lie in the boundary plane {boundary_plane}.")
        directions = [boundary_plane, rotation_axis, np.cross(boundary_plane, rotation_axis).tolist()]
        rows = [self.get_shortest_lattice_vector(direction) for direction in directions]
        return [(rows[0] * number_of_periods_across).tolist(), rows[1].tolist(), rows[2].tolist()]

    @staticmethod
    def get_sigma(boundary_plane: List[int]) -> int:
        """
        Σ of the symmetric tilt boundary on a cubic plane (hkl): one in Σ lattice sites is shared by both grains.

        Σ = h²+k²+l² of the plane reduced by the greatest common divisor g of its indices (h²+k²+l² divided by g²), as
        in get_supercell_matrix, halved until odd: in a cubic lattice Σ is odd, and an even h²+k²+l² counts the
        coincidence cell twice over.
        """
        sigma = int(np.dot(boundary_plane, boundary_plane)) // int(np.gcd.reduce(boundary_plane)) ** 2
        while sigma % 2 == 0:
            sigma //= 2
        return sigma

    def get_tilt_angle(self, boundary_plane: List[int], rotation_axis: List[int]) -> float:
        """
        The angle between the two grains about the tilt axis, in degrees.

        Each grain is a reference crystal turned by ±θ/2 about the axis; the reference has its shortest index direction
        ⟂ axis ([100] about [001], [001] about [1-10]) along the boundary normal, as in Tschopp's tables. So θ is twice
        the angle between the normal [hkl] and the nearest of those directions, from the cosine of their dot product.
        """
        perpendicular_directions = self.candidate_directions[self.candidate_directions @ rotation_axis == 0]
        lengths_squared = (perpendicular_directions**2).sum(axis=1)
        shortest_directions = perpendicular_directions[lengths_squared == lengths_squared.min()]
        cosines = (
            np.abs(shortest_directions @ boundary_plane)
            / np.linalg.norm(shortest_directions, axis=1)
            / np.linalg.norm(boundary_plane)
        )
        # Capped at 1, which rounding can exceed for parallel directions.
        return float(2 * np.degrees(np.arccos(min(cosines.max(), 1.0))))

    @cached_property
    def match_holders(self) -> List[SymmetricGrainBoundaryMatchHolder]:
        """
        The planes about rotation_axis whose tilt angle is within angle_tolerance of target_angle, smallest Σ first.
        """
        if self.rotation_axis is None or self.target_angle is None:
            raise ValueError("match_holders needs rotation_axis and target_angle.")
        # Each plane once: indices without a common factor, and of (hkl) and (-h-k-l) the one whose first index is > 0.
        planes = [
            plane
            for plane in self.candidate_directions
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
