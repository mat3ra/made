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

from ..rings import get_columns
from .utils.holders import MatchedSubstrateFilmConfigurationHolder
from .zsl import ZSLInterfaceAnalyzer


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
        column_elements = set(zip(get_columns(self.layer)[1].tolist(), self.layer.basis.elements.values))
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
