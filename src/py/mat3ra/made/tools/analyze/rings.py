from collections import Counter
from functools import cached_property
from typing import Dict, List, Tuple

import numpy as np
from mat3ra.made.material import Material
from scipy.spatial import cKDTree

from . import BaseMaterialAnalyzer
from .utils import ORIGINAL_CELL_COPY, get_in_plane_periodic_images

# Ring size of the perfect honeycomb; every other size is a defect ring.
HEXAGON_SIZE = 6
# Decimals of in-plane crystal coordinates that make two atoms one column: 1e-4 of the cell is far below any
# interatomic distance and far above rounding noise, so MoS2's two S, one above the other, merge.
COLUMN_DECIMALS = 4
# Columns closer than this × bond length are bonded: room for the bonds a boundary stretches, and below the second
# neighbours of a honeycomb at √3 ≈ 1.73 × bond length.
BOND_CUTOFF_FACTOR = 1.2
# A periodic cell of two mirrored grains has two boundary lines, at crystal x = 0 and x = 1/2.
NUMBER_OF_BOUNDARY_LINES = 2


class RingsAnalyzer(BaseMaterialAnalyzer):
    """
    Finds the rings of a 2D layer such as graphene, h-BN or MoS2: the closed loops of bonded atoms, which are hexagons
    in the perfect crystal and 5-, 7-, 4- or 8-membered rings at a grain boundary.

    Atoms are read as columns (see columns). The centre of each ring is its ring centre; in the perfect layer the ring
    centres form a triangular lattice, from which the grain-boundary builder places the atoms.
    """

    @cached_property
    def columns(self) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        """
        The layer's columns: in-plane atom sites seen from above, where atoms stacked on top of each other, like MoS2's
        two S, count as one site.

        Atoms whose in-plane crystal coordinates agree to COLUMN_DECIMALS are one column. Returns the columns' in-plane
        crystal coordinates in [0, 1), the column of each atom, the element of each column, and the two in-plane
        lattice vectors (Angstrom).
        """
        crystal = self.material.clone()
        crystal.to_crystal()
        coordinates = np.array(crystal.basis.coordinates.values)
        # Wrapped into [0, 1) before and after rounding, so that 0.99999 and 0 are one site.
        in_plane_sites = np.round(coordinates[:, :2] % 1.0, COLUMN_DECIMALS) % 1.0
        _, first_atom_by_column, column_by_atom = np.unique(
            in_plane_sites, axis=0, return_index=True, return_inverse=True
        )
        elements = np.array(crystal.basis.elements.values)
        in_plane_vectors = np.array(crystal.lattice.vector_arrays)[:2, :2]
        columns = coordinates[first_atom_by_column, :2] % 1.0
        return columns, column_by_atom.ravel(), elements[first_atom_by_column], in_plane_vectors

    @property
    def columns_in_rectangular_cell(self) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        """
        The columns of a layer in a rectangular cell, in Angstrom along its sides: crystal coordinates × side lengths.

        Returns the column positions, the column of each atom, the element of each column as an integer index, and the
        cell's two side lengths. The grain-boundary builder works in this frame.
        """
        columns, column_by_atom, elements, in_plane_vectors = self.columns
        cell_lengths = np.linalg.norm(in_plane_vectors, axis=1)
        return columns * cell_lengths, column_by_atom, np.unique(elements, return_inverse=True)[1], cell_lengths

    @property
    def ring_centre_layer(self) -> Material:
        """
        A copy of the layer whose only atom sits at the centre of its hexagon, the honeycomb's empty site, at the
        layer's mean height.

        The two columns A, B (see columns) and the empty site of a honeycomb are evenly spaced along one line, by the
        vector B − A (a third of a lattice vector), so the empty site is B + (B − A) = 2B − A, in crystal coordinates
        wrapped into [0, 1). Supercells of this layer give the ring centres of a grain.
        """
        layer = self.material.clone()
        layer.to_crystal()
        first_column, second_column = self.columns[0][:2]
        mean_height = float(np.mean(np.array(layer.basis.coordinates.values)[:, 2]))
        layer.basis.filter_atoms_by_ids([layer.basis.elements.ids[0]])
        layer.set_coordinates([[*((2 * second_column - first_column) % 1.0).tolist(), mean_height]])
        return layer

    def get_bond_half_edges(self, cutoff: float) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
        """
        The bonds: pairs of columns closer than cutoff (Angstrom), across the cell edge too.

        Neighbours are searched among the columns repeated in the 3x3 copies of the cell (get_in_plane_periodic_images).
        Each bond is listed from both ends, as a half-edge (a bond with a direction). Returns the start column of each
        half-edge, the end column's index in the 3x3 list (column = index % N, copy = index // N, N columns), and the
        vector from start to end (Angstrom).
        """
        columns, _, _, in_plane_vectors = self.columns
        positions = columns @ in_plane_vectors
        periodic_positions = get_in_plane_periodic_images(positions, in_plane_vectors)
        neighbors_by_column = cKDTree(periodic_positions).query_ball_point(positions, cutoff)
        start_columns = np.repeat(np.arange(len(positions)), [len(neighbors) for neighbors in neighbors_by_column])
        end_images = np.concatenate(neighbors_by_column).astype(int)
        # Each column finds itself in the original cell; that is not a bond.
        is_bond = end_images != start_columns + ORIGINAL_CELL_COPY * len(positions)
        bond_vectors = periodic_positions[end_images[is_bond]] - positions[start_columns[is_bond]]
        return start_columns[is_bond], end_images[is_bond], bond_vectors

    @staticmethod
    def get_rings(
        start_columns: np.ndarray, end_images: np.ndarray, bond_vectors: np.ndarray, number_of_columns: int
    ) -> List[List[int]]:
        """
        The rings, each as its columns in order, from the half-edges of get_bond_half_edges.

        The bonds of a periodic layer form a network on a torus, and its rings are the faces of that network. A face is
        walked along half-edges: arriving at a column, take the reverse of the half-edge just walked, and leave by the
        half-edge next to it clockwise. Turning the same way at every column keeps the face on the same side, so the
        walk closes after going once around it. Each half-edge borders exactly one face, so a walk from every half-edge
        not yet walked finds every ring once.
        """
        end_columns, end_copies = end_images % number_of_columns, end_images // number_of_columns
        half_edge_by_start_end_and_copy = {
            key: index for index, key in enumerate(zip(start_columns, end_columns, end_copies))
        }
        angles = np.arctan2(bond_vectors[:, 1], bond_vectors[:, 0])
        # The half-edges leaving each column, counter-clockwise.
        half_edges_by_column = [
            sorted(np.flatnonzero(start_columns == column), key=lambda half_edge: angles[half_edge])
            for column in range(number_of_columns)
        ]
        unvisited, rings = set(range(len(start_columns))), []
        while unvisited:
            half_edge, ring = min(unvisited), []
            while half_edge in unvisited:
                unvisited.discard(half_edge)
                ring.append(start_columns[half_edge])
                # The reverse bond lies in the copy shifted the opposite way.
                reverse_copy = 2 * ORIGINAL_CELL_COPY - end_copies[half_edge]
                reverse = half_edge_by_start_end_and_copy[
                    (end_columns[half_edge], start_columns[half_edge], reverse_copy)
                ]
                half_edges_at_end = half_edges_by_column[end_columns[half_edge]]
                # One step back in counter-clockwise order is the next half-edge clockwise.
                half_edge = half_edges_at_end[half_edges_at_end.index(reverse) - 1]
            rings.append(ring)
        return rings

    def get_defect_rings_and_homo_bonds_by_line(
        self, bond_length: float, cutoff_factor: float = BOND_CUTOFF_FACTOR
    ) -> List[Tuple[str, Dict]]:
        """
        For each of the two grain-boundary lines of the cell, at crystal x = 0 and 1/2: the sizes of its defect rings
        (all rings other than hexagons), e.g. "5|7", or "6" if none, and its homo bonds (B–B, N–N) counted by element,
        none in a one-element layer.

        Bonds join columns closer than cutoff_factor × bond_length (Angstrom). A ring or bond belongs to the line
        nearest its first column.
        """
        columns, _, elements, _ = self.columns
        start_columns, end_images, bond_vectors = self.get_bond_half_edges(cutoff_factor * bond_length)
        rings = self.get_rings(start_columns, end_images, bond_vectors, len(columns))
        # x × 2 rounds to 0, 1 or 2; 2 is the line at x = 1, which is the line at x = 0.
        line_by_column = np.round(columns[:, 0] * NUMBER_OF_BOUNDARY_LINES).astype(int) % NUMBER_OF_BOUNDARY_LINES
        end_columns = end_images % len(columns)
        # Each bond once, from its lower-numbered end.
        is_homo_bond = (
            (elements[start_columns] == elements[end_columns])
            & (start_columns < end_columns)
            & (len(set(elements)) > 1)
        )
        rings_and_homo_bonds_by_line = []
        for line in range(NUMBER_OF_BOUNDARY_LINES):
            defect_ring_sizes = sorted(
                len(ring) for ring in rings if len(ring) != HEXAGON_SIZE and line_by_column[ring[0]] == line
            )
            homo_bond_starts = start_columns[is_homo_bond & (line_by_column[start_columns] == line)]
            homo_bonds_by_element = Counter(elements[homo_bond_starts].tolist())
            defect_rings = "|".join(str(size) for size in defect_ring_sizes) or str(HEXAGON_SIZE)
            rings_and_homo_bonds_by_line.append((defect_rings, dict(homo_bonds_by_element)))
        return rings_and_homo_bonds_by_line
