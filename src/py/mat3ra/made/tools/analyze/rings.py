from collections import Counter
from functools import cached_property
from typing import Dict, List, Tuple

import numpy as np
from mat3ra.made.material import Material
from scipy.spatial import cKDTree

from . import BaseMaterialAnalyzer
from .utils import get_in_plane_periodic_images

HOME_BLOCK = 4


class RingsAnalyzer(BaseMaterialAnalyzer):
    """
    A layer's columns of atoms, the bonds between them and the rings these close, and its ring centres.
    """

    @cached_property
    def columns(self) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        """
        The layer seen from above: its columns of atoms (MoS2's sulfur pairs are one) in crystal coordinates, the column
        of each atom, the element of each column, and the in-plane lattice vectors.
        """
        crystal = self.material.clone()
        crystal.to_crystal()
        coordinates = np.array(crystal.basis.coordinates.values)
        rounded = np.round(coordinates[:, :2] % 1.0, 4) % 1.0
        _, first_atoms, column_of_atom = np.unique(rounded, axis=0, return_index=True, return_inverse=True)
        elements, vectors = np.array(crystal.basis.elements.values), np.array(crystal.lattice.vector_arrays)[:2, :2]
        return coordinates[first_atoms, :2] % 1.0, column_of_atom.ravel(), elements[first_atoms], vectors

    @property
    def columns_in_cell(self) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        # In the rectangular cell's frame (Angstrom), elements as indices.
        columns, column_of_atom, elements, vectors = self.columns
        cell = np.linalg.norm(vectors, axis=1)
        return columns * cell, column_of_atom, np.unique(elements, return_inverse=True)[1], cell

    @property
    def ring_centre_layer(self) -> Material:
        # The honeycomb's empty site: 2B − A of its first two atoms.
        layer = self.material.clone()
        layer.to_crystal()
        first, second = np.array(layer.basis.coordinates.values)[:2]
        layer.basis.filter_atoms_by_ids([layer.basis.elements.ids[0]])
        layer.set_coordinates([(2 * second - first).tolist()])
        return layer

    def get_bonds(self, cutoff: float) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
        """
        Columns closer than the cutoff, as half-edges: first column, periodic image of the second, bond vector.
        """
        columns, _, _, vectors = self.columns
        points = columns @ vectors
        images = get_in_plane_periodic_images(points, vectors)
        neighbors = cKDTree(images).query_ball_point(points, cutoff)
        first = np.repeat(np.arange(len(points)), [len(near) for near in neighbors])
        image = np.concatenate(neighbors).astype(int)
        bonded = image != first + HOME_BLOCK * len(points)
        return first[bonded], image[bonded], images[image[bonded]] - points[first[bonded]]

    @staticmethod
    def get_rings(
        first: np.ndarray, image: np.ndarray, bond_vectors: np.ndarray, number_of_columns: int
    ) -> List[List[int]]:
        """
        The faces of the bond network, walked by turning to the next bond clockwise at each column.
        """
        second, block = image % number_of_columns, image // number_of_columns
        half_edges = {key: index for index, key in enumerate(zip(first, second, block))}
        angles = np.arctan2(bond_vectors[:, 1], bond_vectors[:, 0])
        half_edges_by_column = [
            sorted(np.flatnonzero(first == column), key=lambda edge: angles[edge])
            for column in range(number_of_columns)
        ]
        unvisited, rings = set(range(len(first))), []
        while unvisited:
            edge, ring = min(unvisited), []
            while edge in unvisited:
                unvisited.discard(edge)
                ring.append(first[edge])
                back = half_edges[(second[edge], first[edge], 2 * HOME_BLOCK - block[edge])]
                column_half_edges = half_edges_by_column[second[edge]]
                edge = column_half_edges[column_half_edges.index(back) - 1]
            rings.append(ring)
        return rings

    def get_rings_by_line(self, bond_length: float, cutoff_factor: float = 1.2) -> List[Tuple[str, Dict]]:
        """
        Per boundary line, at crystal x = 0 and 1/2: its defect rings, e.g. "5|7" ("6" if none), and its homo bonds by
        element (none in a one-element layer). Bonds join columns closer than cutoff_factor × bond_length.
        """
        columns, _, elements, _ = self.columns
        first, image, bond_vectors = self.get_bonds(cutoff_factor * bond_length)
        rings = self.get_rings(first, image, bond_vectors, len(columns))
        line_of_column = np.round(columns[:, 0] * 2).astype(int) % 2
        second = image % len(columns)
        homo_bonds = (elements[first] == elements[second]) & (first < second) & (len(set(elements)) > 1)
        by_line = []
        for line in (0, 1):
            defects = sorted(len(ring) for ring in rings if len(ring) != 6 and line_of_column[ring[0]] == line)
            homo_bonds_at_line = Counter(elements[first[homo_bonds & (line_of_column[first] == line)]].tolist())
            by_line.append(("|".join(str(size) for size in defects) or "6", dict(homo_bonds_at_line)))
        return by_line
