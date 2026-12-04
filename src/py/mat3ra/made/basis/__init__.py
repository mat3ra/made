from typing import Any, Dict, List, Optional, Union

import numpy as np
from mat3ra.code.array_with_ids import ArrayWithIds
from mat3ra.code.constants import HASH_TOLERANCE
from mat3ra.code.entity import InMemoryEntityPydantic
from mat3ra.esse.models.core.abstract.matrix_3x3 import Matrix3x3Schema
from mat3ra.esse.models.properties_directory.enum_options import ProtoPropertyEnum
from mat3ra.esse.models.properties_directory.structural.basis_with_atomic_properties import (
    BasisUnitsEnum,
    BasisWithAtomicPropertiesSchema,
)
from mat3ra.made.basis.atomic_properties import AtomicProperties
from mat3ra.made.basis.coordinates import Coordinates
from mat3ra.made.cell import Cell
from mat3ra.utils.rounding import round_custom
from pydantic import Field, field_serializer
from scipy.spatial import cKDTree


def get_overlapping_coordinates(
    coordinate: List[float],
    coordinates: List[List[float]],
    threshold: float = 0.01,
) -> List[List[float]]:
    """
    Find coordinates that are within a certain threshold of a given coordinate.

    Args:
        coordinate (List[float]): The coordinate.
        coordinates (List[List[float]]): The list of coordinates.
        threshold (float): The threshold for the distance, in the units of the coordinates.

    Returns:
        List[List[float]]: The list of overlapping coordinates.
    """
    return [c for c in coordinates if np.linalg.norm(np.array(c) - np.array(coordinate)) < threshold]


class Basis(BasisWithAtomicPropertiesSchema, InMemoryEntityPydantic):
    elements: ArrayWithIds
    coordinates: Coordinates
    cell: Cell = Field(Cell(), exclude=True)
    atomic_properties: AtomicProperties = Field(default_factory=AtomicProperties)
    DEFAULT_COORDINATE_PROXIMITY_TOLERANCE: float = Field(
        0.1, exclude=True
    )  # Angstroms, used for checking overlapping coordinates

    def __convert_kwargs__(self, **kwargs: Any) -> Dict[str, Any]:
        if isinstance(kwargs.get("elements"), list):
            kwargs["elements"] = ArrayWithIds.from_list_of_dicts(kwargs["elements"])
        if isinstance(kwargs.get("coordinates"), list):
            kwargs["coordinates"] = Coordinates.from_list_of_dicts(kwargs["coordinates"])
        if isinstance(kwargs.get("atomic_properties"), list):
            kwargs["atomic_properties"] = AtomicProperties.from_list_of_dicts(kwargs["atomic_properties"])
        if isinstance(kwargs.get("cell"), list):
            kwargs["cell"] = Cell.from_vectors_array(kwargs["cell"])
        return kwargs

    def __init__(self, *args: Any, **kwargs: Any):
        kwargs = self.__convert_kwargs__(**kwargs)
        super().__init__(*args, **kwargs)

    @field_serializer("coordinates")
    def serialize_coordinates(self, coordinates: Coordinates) -> List[Dict[str, Any]]:
        """
        Rounding can take a crystal coordinate in [0, 1) to 1, which is stored as 0. A coordinate outside [0, 1) is
        where a builder put it and is stored rounded only, as are cartesian coordinates; memory keeps them as computed.
        """
        stored_coordinates = coordinates.to_dict()
        if self.is_in_crystal_units:
            for stored_coordinate, value in zip(stored_coordinates, coordinates.values):
                stored_coordinate["value"] = [
                    rounded % 1 if 0 <= computed < 1 else rounded
                    for computed, rounded in zip(value, stored_coordinate["value"])
                ]
        return stored_coordinates

    @property
    def coordinates_as_kdtree(self):
        return cKDTree(np.array(self.coordinates.values))

    def get_coordinates_colliding_pairs(self, tolerance=DEFAULT_COORDINATE_PROXIMITY_TOLERANCE):
        return self.coordinates_as_kdtree.query_pairs(r=tolerance)

    @property
    def number_of_atoms(self) -> int:
        return len(self.elements.values)

    @property
    def constraints(self) -> ArrayWithIds:
        return self.atomic_properties.get_by_name(ProtoPropertyEnum.atomic_constraints)

    @property
    def labels(self) -> ArrayWithIds:
        return self.atomic_properties.get_by_name(ProtoPropertyEnum.atomic_labels)

    @property
    def atomic_labels_array(self) -> List[Optional[int]]:
        """Returns the label of each atom, None where an atom has none, e.g. [1, 2, None, None]."""
        return self.labels.to_padded_array_of_values(self.elements.ids, None)

    @property
    def arrays_with_ids(self) -> List[ArrayWithIds]:
        """The basis' arrays keyed by atom id."""
        return [self.elements, self.coordinates, *(item.values for item in self.atomic_properties.root)]

    @classmethod
    def from_dict(
        cls,
        elements: List[Dict],
        coordinates: List[Dict],
        units: str,
        cell: List[List[float]],
        atomic_properties: Optional[List[Dict]] = None,
    ) -> "Basis":
        return Basis(
            elements=ArrayWithIds.from_list_of_dicts(elements),
            coordinates=Coordinates.from_list_of_dicts(coordinates),
            units=units,
            cell=Cell.from_vectors_array(cell),
            atomic_properties=AtomicProperties.from_list_of_dicts(atomic_properties or []),
        )

    @property
    def hash_string(self) -> str:
        """
        Mirrors JS Basis.hashString (getAsSortedString in crystal units).
        Takes the standard representation, rounds each coordinate with round_custom and wraps again, as JS
        getAsSortedString does, then builds sorted atom strings.
        """
        standard_basis = self.clone()
        standard_basis.to_standard_representation()
        labels_map = {lbl["id"]: str(lbl["value"]) for lbl in self.labels.to_dict()}
        parts = []
        for elem, coord in zip(standard_basis.elements.to_dict(), standard_basis.coordinates.to_dict()):
            label = labels_map.get(elem["id"], "")
            rounded = [f"{round_custom(value, HASH_TOLERANCE) % 1:g}" for value in coord["value"]]
            parts.append(f"{elem['value']}{label} {','.join(rounded)}")
        return ";".join(sorted(parts)) + ";"

    def to_standard_representation(self):
        """
        Crystal coordinates, each a standard coordinate, as JS Basis.toStandardRepresentation.
        """
        self.to_crystal()
        self.coordinates.map_array_in_place(Coordinates.to_standard_coordinate)

    @property
    def is_in_crystal_units(self):
        return self.units == BasisUnitsEnum.crystal

    @property
    def is_in_cartesian_units(self):
        return self.units == BasisUnitsEnum.cartesian

    def to_cartesian(self):
        if self.is_in_cartesian_units:
            return
        self.coordinates.map_array_in_place(self.cell.convert_point_to_cartesian)
        self.units = BasisUnitsEnum.cartesian

    def to_crystal(self):
        if self.is_in_crystal_units:
            return
        self.coordinates.map_array_in_place(self.cell.convert_point_to_crystal)
        self.units = BasisUnitsEnum.crystal

    def add_atom(
        self,
        element="Si",
        coordinate: Optional[List[float]] = None,
        use_cartesian_coordinates: bool = False,
        force: bool = False,
        label: Optional[int] = None,
    ):
        """
        Add an atom to the basis at a specified coordinate. Check that no other atom is overlapping with it.

        Args:
            element (str): Element symbol of the atom to be added.
            coordinate (List[float]): Coordinate of the atom to be added.
            use_cartesian_coordinates (bool): Whether the coordinate is in Cartesian units (or crystal by default).
            force (bool): Whether to force adding the atom even if it overlaps with another atom.
            label (int|None): Label of the atom to be added.
        """
        if coordinate is None:
            coordinate = [0, 0, 0]
        if use_cartesian_coordinates and self.is_in_crystal_units:
            coordinate = self.cell.convert_point_to_crystal(coordinate)
        if not use_cartesian_coordinates and self.is_in_cartesian_units:
            coordinate = self.cell.convert_point_to_cartesian(coordinate)
        cartesian_coordinates_for_overlap_check = [
            self.cell.convert_point_to_cartesian(coord) for coord in self.coordinates.values
        ]
        cartesian_coordinate_for_overlap_check = self.cell.convert_point_to_cartesian(coordinate)
        if get_overlapping_coordinates(
            cartesian_coordinate_for_overlap_check, cartesian_coordinates_for_overlap_check, threshold=0.01
        ):
            if force:
                print(f"Warning: Overlapping coordinates found for {coordinate}. Adding atom anyway.")
            else:
                print(f"Warning: Overlapping coordinates found for {coordinate}. Not adding atom.")
                return
        self.elements.add_item(element)
        self.coordinates.add_item(coordinate)
        if label is not None:
            self.labels.add_item(label, self.elements.ids[-1])

    def add_atoms_from_another_basis(self, other_basis: "Basis"):
        """
        Add atoms from another basis to this basis.

        Args:
            other_basis (Basis): The other basis to add atoms from.
        """

        id_offset = max(self.elements.ids, default=-1) + 1
        for array, other_array in zip(self.arrays_with_ids, other_basis.arrays_with_ids):
            for value, atom_id in zip(other_array.values, other_array.ids):
                array.add_item(value, atom_id + id_offset)

    def remove_atom_by_id(self, id: int):
        if id not in self.elements.ids:
            raise ValueError(f"Atom {id} not found")
        self.filter_atoms_by_ids(id, invert=True)

    def remove_atoms_by_elements(self, values: Union[List[str], str]) -> "Basis":
        if isinstance(values, str):
            values = [values]
        ids_to_remove = [
            id_ for value in values for id_, v in zip(self.elements.ids, self.elements.values) if v == value
        ]
        self.filter_atoms_by_ids(ids_to_remove, invert=True)
        return self

    def filter_atoms_by_ids(self, ids: Union[List[int], int], invert: bool = False, reset_ids=False) -> "Basis":
        for array in self.arrays_with_ids:
            array.filter_by_ids(ids, invert)
        if reset_ids:
            index_by_atom_id = {atom_id: index for index, atom_id in enumerate(self.elements.ids)}
            for array in self.arrays_with_ids:
                array.ids = [index_by_atom_id[atom_id] for atom_id in array.ids]
        return self

    def filter_atoms_by_labels(self, labels: List[int]) -> "Basis":
        self.labels.filter_by_values(labels)
        return self.filter_atoms_by_ids(self.labels.ids)

    def set_labels_from_list(self, labels: Optional[List[int]]) -> None:
        """
        Set the labels of the basis from a list of labels (i. e. [1,1,1] for a 3-atom basis).
            If None or [] are passed, the labels are removed (set to an empty array).
        """
        num_atoms = len(self.elements.values)

        if labels is None or len(labels) == 0:
            self.atomic_properties.set_by_name(ProtoPropertyEnum.atomic_labels, ArrayWithIds.from_values([]))
            return

        if len(labels) != num_atoms:
            raise ValueError(f"Number of labels ({len(labels)}) must match number of atoms ({num_atoms})")

        self.atomic_properties.set_by_name(
            ProtoPropertyEnum.atomic_labels,
            ArrayWithIds(values=list(labels), ids=list(self.elements.ids)),
        )

    def transform_by_matrix(self, matrix: Matrix3x3Schema) -> None:
        original_is_in_crystal_units = self.is_in_crystal_units
        self.to_crystal()
        matrix_np = np.array(matrix)
        new_coordinates = np.dot(self.coordinates.values, matrix_np)
        self.coordinates.values = new_coordinates.tolist()
        if not original_is_in_crystal_units:
            self.to_cartesian()

    # TODO: add/update test for this method
    def resolve_colliding_coordinates(self, tolerance=DEFAULT_COORDINATE_PROXIMITY_TOLERANCE):
        """
        Find all atoms that are within distance tolerance and only keep the last one, remove other sites.

        Args:
            tolerance (float): The distance tolerance in angstroms.
        """
        original_is_in_crystal = self.is_in_crystal_units
        self.to_cartesian()
        ids_to_remove = set()
        atom_ids = self.coordinates.ids
        for index_1, index_2 in self.get_coordinates_colliding_pairs(tolerance):
            ids_to_remove.add(atom_ids[index_1])  # Keep the last one in the pair

        self.filter_atoms_by_ids(list(ids_to_remove), invert=True, reset_ids=True)
        if original_is_in_crystal:
            self.to_crystal()
