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

from ..rings import HEXAGON_SIZE, NUMBER_OF_BOUNDARY_LINES, RingsAnalyzer
from ..utils import IMAGE_SHIFTS, ORIGINAL_CELL_COPY, get_in_plane_periodic_images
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
# In a honeycomb the lattice constant, which is also the second-neighbour distance, is √3 × the bond length.
LATTICE_CONSTANT_PER_BOND_LENGTH = np.sqrt(3)
# In a hexagonal lattice n²+nm+m² is divisible by 3 exactly when n − m is; then the coincidence cell is 3 times smaller.
HEXAGONAL_SIGMA_DIVISOR = 3
# Two neighbouring triangles whose circumcentres are closer than this (Angstrom) share one circle through their four
# ring centres: far below the spacing of ring centres (the lattice constant, 2.5–3.2 Å) and far above rounding noise.
SAME_CIRCLE_TOLERANCE = 1e-3
# Corner index pairs of the three edges of a triangle.
TRIANGLE_EDGES = [[0, 1], [1, 2], [2, 0]]
EDGES_PER_TRIANGLE = len(TRIANGLE_EDGES)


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


class SymmetricGrainBoundaryLinearAnalyzer(InMemoryEntityPydantic):
    """
    Finds symmetric tilt grain boundaries of a hexagonal 2D layer, such as graphene or h-BN: grain 2 is the mirror
    image of grain 1 across a line.

    The line is named (n,m)|(m,n), (n,m) its direction in the chiral basis (a, a + b at 60°), and N = n²+nm+m². The
    tilt angle is that of the lattice, whatever the elements: h-BN (3,1) is 32.20°. match_holders lists the (n,m),
    0 < m < n ≤ max_index, within angle_tolerance of target_angle (degrees), smallest Σ first.
    """

    layer: Material
    target_angle: Optional[float] = None
    angle_tolerance: float = DEFAULT_ANGLE_TOLERANCE
    max_index: int = DEFAULT_MAX_INDEX

    @model_validator(mode="after")
    def _refuse_non_hexagonal(self):
        """
        Raises a ValueError unless the layer is one honeycomb: a hexagonal lattice with two columns of one element
        each, which a bulk stack of layers is not.
        """
        column_element_pairs = set(
            zip(RingsAnalyzer(material=self.layer).columns[1].tolist(), self.layer.basis.elements.values)
        )
        if self.layer.lattice.type_value != "HEX" or len(column_element_pairs) != 2:
            raise ValueError(f"A symmetric linear grain boundary needs a hexagonal layer; {self.layer.name} is not.")
        return self

    @staticmethod
    def get_tilt_angle(boundary_vector: List[int]) -> float:
        """
        The tilt angle θ between the two grains of the boundary (n,m)|(m,n), in degrees.

        θ is the angle between the lattice vectors (n,m) and (m,n). With |a| = |b| = 1 and a·b = ½ in the chiral basis,
        (n,m)·(m,n) = (n²+4nm+m²)/2 and |(n,m)|² = n²+nm+m², so cos θ = (n²+4nm+m²) / (2(n²+nm+m²)).
        """
        n, m = boundary_vector
        return float(np.degrees(np.arccos((n * n + 4 * n * m + m * m) / (2 * (n * n + n * m + m * m)))))

    @staticmethod
    def get_sigma(boundary_vector: List[int]) -> int:
        """
        Σ of the boundary (n,m)|(m,n): one in Σ lattice sites is shared by both grains.

        Σ = n²+nm+m², the number of lattice sites in the coincidence cell, divided by 3 when divisible by 3, because
        then the coincidence cell is 3 times smaller.
        """
        n, m = boundary_vector
        sigma = n * n + n * m + m * m
        return sigma // HEXAGONAL_SIGMA_DIVISOR if sigma % HEXAGONAL_SIGMA_DIVISOR == 0 else sigma

    @staticmethod
    def get_bond_length(layer: Material) -> float:
        """
        The distance between bonded atoms of a honeycomb layer, a/√3, in Angstrom.
        """
        return float(layer.lattice.a / LATTICE_CONSTANT_PER_BOND_LENGTH)

    def get_boundary_period(self, boundary_vector: List[int]) -> float:
        """
        The length after which the boundary line repeats, in Angstrom: the length of the lattice vector (n,m),
        a√(n²+nm+m²).
        """
        n, m = boundary_vector
        return float(self.layer.lattice.a * np.sqrt(n * n + n * m + m * m))

    def get_supercell_matrix(self, boundary_vector: List[int], number_of_periods_across: int = 1) -> List[List[int]]:
        """
        The rectangular supercell of one grain, rows in the layer's lattice vectors: x across the line, y along it, z
        the layer normal.

        y is (n,m). x is (n + 2m, −(2n + m)), whose dot product with (n,m) in the chiral basis is 0, divided by the
        greatest common divisor of its components to be the shortest such lattice vector, repeated
        number_of_periods_across times and reversed if needed to make the cell right-handed.
        """
        in_plane_vectors = np.array(self.layer.lattice.vector_arrays)[:2, :2]
        # Lattice vectors at 60° are the chiral basis; at 120° its second vector is a + b.
        vectors_at_60_degrees = in_plane_vectors[0] @ in_plane_vectors[1] > 0
        chiral_basis = np.array([[1, 0], [0, 1]] if vectors_at_60_degrees else [[1, 0], [1, 1]])
        n, m = boundary_vector
        along = np.array([n, m]) @ chiral_basis
        across = np.array([n + 2 * m, -2 * n - m]) // np.gcd(n + 2 * m, 2 * n + m) @ chiral_basis
        across *= number_of_periods_across * int(np.sign(np.linalg.det([across, along])))
        return [[*across.tolist(), 0], [*along.tolist(), 0], [0, 0, 1]]

    @cached_property
    def match_holders(self) -> List[SymmetricGrainBoundaryMatchHolder]:
        """
        The (n,m) without a common factor, 0 < m < n ≤ max_index, whose tilt angle is within angle_tolerance of
        target_angle, smallest Σ first.
        """
        if self.target_angle is None:
            raise ValueError("match_holders needs target_angle.")
        vectors = [[n, m] for n in range(1, self.max_index + 1) for m in range(1, n) if np.gcd(n, m) == 1]
        matches = [
            vector for vector in vectors if abs(self.get_tilt_angle(vector) - self.target_angle) <= self.angle_tolerance
        ]
        matches.sort(key=self.get_sigma)
        return [
            SymmetricGrainBoundaryMatchHolder(
                match_id=match_id, boundary=vector, sigma=self.get_sigma(vector), angle=self.get_tilt_angle(vector)
            )
            for match_id, vector in enumerate(matches)
        ]


class SymmetricGrainBoundaryLinearRingNetworkAnalyzer(BaseModel):
    """
    Finds where the atoms of a 2D grain boundary go, from where its rings are (Ophus et al., PRB 92, 205402, 2015).

    In a layer where every atom has three bonds, each atom is where three rings meet, and each bond lies between two
    rings. So the ring centres of the two stacked grains are joined into triangles (a Delaunay triangulation): the
    centroid of each triangle is an atom site, two sites whose triangles share an edge are bonded, and a ring centre
    with k triangles around it is a k-membered ring. Each column of atoms is then moved to its own site.

    Inputs are in Angstrom in a rectangular cell (RingsAnalyzer.columns_in_rectangular_cell): column_positions and
    their column_elements (integers), ring_centres, and cell_lengths. Triangles are rows of three indices into the
    ring centres repeated in the 3x3 copies of the cell (get_in_plane_periodic_images): centre = index % N, copy =
    index // N, N ring centres.
    """

    model_config = ConfigDict(arbitrary_types_allowed=True)

    column_positions: np.ndarray
    column_elements: np.ndarray
    ring_centres: np.ndarray
    cell_lengths: np.ndarray

    def get_original_cell_triangles(self, triangles: np.ndarray) -> np.ndarray:
        """
        Marks the triangles of the original cell, each triangle once among its 3x3 periodic copies: the copy whose
        lowest-numbered ring centre is in the original cell.
        """
        number_of_centres = len(self.ring_centres)
        lowest_corners = triangles[np.arange(len(triangles)), np.argmin(triangles % number_of_centres, axis=1)]
        return lowest_corners // number_of_centres == ORIGINAL_CELL_COPY

    def get_ring_sizes(self, triangles: np.ndarray) -> np.ndarray:
        """
        The size of the ring at each ring centre: the number of triangles of the original cell meeting there, one atom
        each.

        HEXAGON_SIZE is a hexagon.
        """
        corner_centres = triangles[self.get_original_cell_triangles(triangles)].ravel() % len(self.ring_centres)
        return np.bincount(corner_centres, minlength=len(self.ring_centres))

    def get_unpartnered_defect_rings(self, triangles: np.ndarray) -> np.ndarray:
        """
        Defect rings (non-hexagons) sharing no bond with a defect ring of another size: "5|7" names a 5 and a 7 sharing
        a bond.

        Two rings share a bond where a triangle edge joins their centres; each edge is read in both directions.
        """
        ring_sizes = self.get_ring_sizes(triangles)
        original_cell_triangles = triangles[self.get_original_cell_triangles(triangles)]
        centre_pairs = (original_cell_triangles[:, TRIANGLE_EDGES] % len(self.ring_centres)).reshape(-1, 2)
        centre_pairs = np.vstack([centre_pairs, centre_pairs[:, ::-1]])
        first_sizes, second_sizes = ring_sizes[centre_pairs].T
        is_defect_pair = (first_sizes != HEXAGON_SIZE) & (second_sizes != HEXAGON_SIZE) & (first_sizes != second_sizes)
        partnered_rings = centre_pairs[is_defect_pair, 0]
        return np.setdiff1d(np.flatnonzero(ring_sizes != HEXAGON_SIZE), partnered_rings)

    def get_periodic_edge_key(self, corners: List[int]) -> tuple:
        """
        A triangle edge, given as two indices into the 3x3 list, as (ring centre, ring centre, shift between their
        copies in lattice vectors).

        Every periodic copy of the edge has the same key; the ends are ordered so that both
        directions do too.
        """
        copies, centres = np.divmod(corners, len(self.ring_centres))
        first, second = sorted(range(2), key=lambda index: (centres[index], tuple(IMAGE_SHIFTS[copies[index]])))
        shift = tuple(IMAGE_SHIFTS[copies[second]] - IMAGE_SHIFTS[copies[first]])
        return int(centres[first]), int(centres[second]), shift

    @staticmethod
    def get_circumcentres(corners: np.ndarray) -> np.ndarray:
        """
        The circumcentre of each triangle, given as its three corners p0, p1, p2 (Angstrom).

        The circumcentre c is equally far from all three corners, so x = c − p0 solves 2 (pi − p0) · x = |pi − p0|² for
        i = 1, 2, a 2x2 linear system; the pseudo-inverse also gives a finite answer for flat triangles, which occur on
        the outer hull of the 3x3 copies.
        """
        edge_vectors = corners[:, 1:] - corners[:, :1]
        return corners[:, 0] + (np.linalg.pinv(2 * edge_vectors) @ (edge_vectors**2).sum(axis=2)[..., None])[..., 0]

    def get_cocircular_triangle_pairs(self, periodic_ring_centres: np.ndarray, triangulation: Delaunay) -> List[tuple]:
        """
        Pairs of neighbouring triangles whose four ring centres lie on one circle, grouped by circle.

        A Delaunay triangulation is unique except where four points lie on one circle: either diagonal of their
        quadrilateral then leaves every circumcircle empty, and the library picks one arbitrarily. Where mirrored
        grains meet, such quadrilaterals occur, and the pick decides the rings: flipping a diagonal takes one triangle
        from each end of the old diagonal and gives one to each end of the new one, changing four ring sizes by one,
        which turns a 5|7 pair into a 4|8 pair or back. The builder makes these choices itself (see
        get_best_diagonal_picks_at_line).

        Method: two triangles sharing an edge lie on one circle when their circumcentres (get_circumcentres) coincide
        within SAME_CIRCLE_TOLERANCE.

        Returns one entry per circle with a copy touching the original cell: the circle's two possible diagonals as
        periodic edge keys, and its copies, each as (first triangle, second triangle, shared corners, opposite corners,
        current diagonal). Keying by periodic edges gives every copy of a circle the same pick, so the triangulation
        stays periodic.
        """
        triangles, neighbor_triangles = triangulation.simplices, triangulation.neighbors
        circumcentres = self.get_circumcentres(periodic_ring_centres[triangles])
        circumcentre_distances = np.linalg.norm(circumcentres[:, None, :] - circumcentres[neighbor_triangles], axis=2)
        # Each pair once, from its lower-numbered triangle.
        is_later_neighbor = neighbor_triangles > np.arange(len(triangles))[:, None]
        first_triangles, neighbor_slots = np.nonzero(
            (circumcentre_distances < SAME_CIRCLE_TOLERANCE) & is_later_neighbor
        )
        copies_by_diagonals: dict = {}
        for first, second in zip(first_triangles, neighbor_triangles[first_triangles, neighbor_slots]):
            shared_corners = sorted(set(triangles[first]) & set(triangles[second]))
            opposite_corners = sorted(set(triangles[first]) ^ set(triangles[second]))
            current_diagonal = self.get_periodic_edge_key(shared_corners)
            diagonals = tuple(sorted((current_diagonal, self.get_periodic_edge_key(opposite_corners))))
            circle_copy = (first, second, shared_corners, opposite_corners, current_diagonal)
            copies_by_diagonals.setdefault(diagonals, []).append(circle_copy)
        number_of_centres = len(self.ring_centres)
        return [
            (diagonals, copies)
            for diagonals, copies in copies_by_diagonals.items()
            if any(
                ORIGINAL_CELL_COPY in triangles[[first, second]] // number_of_centres for first, second, *_ in copies
            )
        ]

    @staticmethod
    def get_triangles_with_picked_diagonals(
        triangles: np.ndarray, circles: List[tuple], picks: np.ndarray
    ) -> np.ndarray:
        """
        The triangles with each co-circular pair split along its picked diagonal, picks[i] = 0 or 1 choosing the first
        or second diagonal of circles[i]. Flipping replaces triangles (s0, s1, o0) and (s0, s1, o1), which share the
        edge s0–s1, with (o0, o1, s0) and (o0, o1, s1).
        """
        flipped_triangles = triangles.copy()
        for (diagonals, copies), pick in zip(circles, picks):
            for first, second, shared_corners, opposite_corners, current_diagonal in copies:
                if current_diagonal != diagonals[pick]:
                    flipped_triangles[first] = [*opposite_corners, shared_corners[0]]
                    flipped_triangles[second] = [*opposite_corners, shared_corners[1]]
        return flipped_triangles

    def get_best_diagonal_picks_at_line(
        self, triangles: np.ndarray, circles: List[tuple], on_line: np.ndarray, centres_on_line: np.ndarray
    ) -> List[np.ndarray]:
        """
        Every pick of diagonals at one line's circles (on_line marks them) that gives that line's ring centres
        (centres_on_line) the fewest odd rings, then the fewest defect rings. A 4|8 core has no odd rings, so it wins
        where one exists, and a rebuild from xy_shift alone finds it again.

        All 2^k picks of the line's k circles are tried. Each line is tried by itself, because trying both together
        costs 2 to the power of all their circles.
        """
        scored_picks = []
        for choice in itertools.product((0, 1), repeat=int(on_line.sum())):
            picks = np.zeros(len(circles), dtype=int)
            picks[on_line] = choice
            flipped_triangles = self.get_triangles_with_picked_diagonals(triangles, circles, picks)
            ring_sizes = self.get_ring_sizes(flipped_triangles)[centres_on_line]
            score = (int(np.sum(ring_sizes % 2)), int(np.sum(ring_sizes != HEXAGON_SIZE)))
            scored_picks.append((score, picks))
        lowest_score = min(score for score, _ in scored_picks)
        return [picks for score, picks in scored_picks if score == lowest_score]

    @cached_property
    def candidate_triangulations(self) -> Tuple[np.ndarray, List[np.ndarray]]:
        """
        The ring centres in their 3x3 periodic copies, and their candidate triangulations: the Delaunay triangulation
        with each combination of the two lines' best diagonal picks.

        Picks that tie on rings can still differ in homo bonds, which only best_network scores.
        """
        periodic_ring_centres = get_in_plane_periodic_images(self.ring_centres, np.diag(self.cell_lengths))
        triangulation = Delaunay(periodic_ring_centres)
        circles = self.get_cocircular_triangle_pairs(periodic_ring_centres, triangulation)
        # The nearest boundary line of each ring centre: x / (half the cell) rounds to 0, 1 or 2, and 2 is line 0.
        line_by_centre = (
            np.round(self.ring_centres[:, 0] / self.cell_lengths[0] * NUMBER_OF_BOUNDARY_LINES).astype(int)
            % NUMBER_OF_BOUNDARY_LINES
        )
        line_by_circle = np.array([line_by_centre[diagonals[0][0]] for diagonals, _ in circles], dtype=int)
        picks_by_line = [
            self.get_best_diagonal_picks_at_line(
                triangulation.simplices, circles, line_by_circle == line, line_by_centre == line
            )
            for line in range(NUMBER_OF_BOUNDARY_LINES)
        ]
        picks_by_triangulation = [first + second for first, second in itertools.product(*picks_by_line)]
        return periodic_ring_centres, [
            self.get_triangles_with_picked_diagonals(triangulation.simplices, circles, picks)
            for picks in picks_by_triangulation
        ]

    def get_atom_sites_and_bonds(
        self, periodic_ring_centres: np.ndarray, triangles: np.ndarray
    ) -> Tuple[np.ndarray, np.ndarray]:
        """
        The atom sites, one at the centroid of each triangle of the original cell (Angstrom), and the bonds as pairs of
        site indices: two sites are bonded when their triangles share an edge.

        Shared edges are found by listing every triangle's edges with sorted corners and sorting the list: an edge
        that appears twice is shared by two triangles. A triangle of a neighbouring copy is mapped to the site of the
        original cell at the same position, wrapped into the cell.
        """
        cell_lengths = self.cell_lengths
        is_original_cell_triangle = self.get_original_cell_triangles(triangles)
        centroids = periodic_ring_centres[triangles].mean(axis=1)
        sites = centroids[is_original_cell_triangle]
        # Wrapped twice, so that a coordinate rounding to the cell length itself becomes 0.
        periodic_tree = cKDTree(np.mod(sites, cell_lengths) % cell_lengths, boxsize=cell_lengths)
        site_by_triangle = periodic_tree.query(np.mod(centroids, cell_lengths) % cell_lengths)[1]
        edges = np.sort(triangles[:, TRIANGLE_EDGES].reshape(-1, 2), axis=1)
        order = np.lexsort((edges[:, 1], edges[:, 0]))
        shared_edges = np.flatnonzero(np.all(edges[order[1:]] == edges[order[:-1]], axis=1))
        # Edge index // EDGES_PER_TRIANGLE is the triangle the edge belongs to.
        triangle_pairs = np.column_stack([order[shared_edges], order[shared_edges + 1]]) // EDGES_PER_TRIANGLE
        triangle_pairs = triangle_pairs[is_original_cell_triangle[triangle_pairs].any(axis=1)]
        return sites, np.unique(np.sort(site_by_triangle[triangle_pairs], axis=1), axis=0)

    @staticmethod
    def get_minimum_image_vectors(sites: np.ndarray, pairs: np.ndarray, cell_lengths: np.ndarray) -> np.ndarray:
        """
        The vector between the two sites of each pair to the nearest periodic copy, in a rectangular cell: each
        component minus the nearest whole number of cell lengths.
        """
        separations = sites[pairs[:, 0]] - sites[pairs[:, 1]]
        return separations - cell_lengths * np.round(separations / cell_lengths)

    def get_site_by_column(self, sites: np.ndarray, bonds: np.ndarray) -> np.ndarray:
        """
        Each column on its own site, at the least total distance moved (linear_sum_assignment, the Hungarian method).

        A network with only even rings, such as the 4|8 core, is two-coloured: every bond joins sites of opposite
        colour, as in the perfect h-BN, where B and N alternate. There each element is held to one colour, because the
        nearest sites alone would put like atoms together; the colours are swapped if most sites' nearest column has
        the other element, so atoms move the least. A network with odd rings has no such colouring: all colours are 0,
        and the distances alone decide.
        """
        column_elements = self.column_elements
        separations = self.column_positions[:, None, :] - sites[None, :, :]
        distances = np.linalg.norm(separations - self.cell_lengths * np.round(separations / self.cell_lengths), axis=2)
        bond_graph = coo_matrix((np.ones(len(bonds)), (bonds[:, 0], bonds[:, 1])), shape=(len(sites), len(sites)))
        # Colour by an even or odd number of bonds from site 0; kept only if no bond joins two sites of one colour.
        colours = shortest_path(bond_graph, directed=False, unweighted=True, indices=0).astype(int) % 2
        colours *= int(not np.any(colours[bonds[:, 0]] == colours[bonds[:, 1]]))
        # Swapped when more than half of the sites disagree with their nearest column.
        colours ^= int(np.mean(column_elements[np.argmin(distances, axis=0)] != colours) > 0.5)
        # A site of the other colour costs more than every distance together.
        return linear_sum_assignment(distances + distances.sum() * (column_elements[:, None] != colours[None, :]))[1]

    @cached_property
    def best_network(self) -> tuple:
        """
        ((homo bonds, longest bond), sites, bonds, site of each column, triangles) of the candidate triangulation with
        the lowest score: the fewest homo bonds (B–B, N–N cost energy), then the least strained (the shortest longest
        bond, Angstrom, rounded to LENGTH_DECIMALS so that networks equal by symmetry tie).
        """
        periodic_ring_centres, triangulations = self.candidate_triangulations
        networks = []
        for triangles in triangulations:
            sites, bonds = self.get_atom_sites_and_bonds(periodic_ring_centres, triangles)
            site_by_column = self.get_site_by_column(sites, bonds)
            element_by_site = np.empty(len(sites), dtype=int)
            element_by_site[site_by_column] = self.column_elements
            homo_bonds = int(np.sum(element_by_site[bonds[:, 0]] == element_by_site[bonds[:, 1]]))
            bond_vectors = self.get_minimum_image_vectors(sites, bonds, self.cell_lengths)
            longest_bond = round(float(np.linalg.norm(bond_vectors, axis=1).max()), LENGTH_DECIMALS)
            networks.append(((homo_bonds, longest_bond), sites, bonds, site_by_column, triangles))
        return min(networks, key=lambda network: network[0])
