from typing import List

import numpy as np
from mat3ra.code.vector import Vector3D
from mat3ra.esse.models.core.abstract.matrix_3x3 import Matrix3x3Schema
from mat3ra.esse.models.core.primitive.axis_3d_names_enum import AxisEnum
from mat3ra.made.material import Material
from mat3ra.made.utils import AXIS_TO_INDEX_MAP

from ...build_components.metadata import MaterialWithBuildMetadata
from ...build_components.operations.core.modifications.perturb import FunctionHolder
from ...convert import from_ase, to_ase
from ...modify import translate_by_vector, wrap_to_unit_cell
from ...third_party import ase_make_supercell
from ...utils import decorator_convert_supercell_matrix_2x2_to_3x3

# Largest difference of the reflection in crystal coordinates from an integer matrix for which the plane counts as a
# mirror plane of the lattice. The lattice is stored to about 1e-6 Angstrom, and the difference is about that times the
# ratio of the longest to the shortest lattice vector, so 1e-4 holds up to a ratio of about 170; Cu (520) repeated 10
# times along the normal (ratio 54) gives 3.1e-5.
INTEGER_MATRIX_TOLERANCE = 1e-4


def translate(material: Material, vector: Vector3D) -> Material:
    return translate_by_vector(material, vector, use_cartesian_coordinates=True)


def translate_atoms(
    material: Material,
    atom_ids: List[int],
    vector: Vector3D,
    use_cartesian_coordinates: bool = True,
) -> Material:
    """
    Translate the given atoms by a vector.

    Basis order is preserved.

    Args:
        material (Material): The material to translate atoms in.
        atom_ids (List[int]): Indices of the atoms to translate.
        vector (Vector3D): The vector to translate the atoms by.
        use_cartesian_coordinates (bool): Whether `vector` is in cartesian coordinates.

    Returns:
        Material: The material with the given atoms translated.

    Raises:
        IndexError: If any atom id is out of range for the basis.
    """
    new_material = material.clone()
    if use_cartesian_coordinates:
        new_material.to_cartesian()
    coordinates: List[List[float]] = [list(coordinate) for coordinate in new_material.basis.coordinates.values]

    out_of_range = [atom_id for atom_id in atom_ids if not -len(coordinates) <= atom_id < len(coordinates)]
    if out_of_range:
        raise IndexError(f"Atom ids {out_of_range} are out of range for a basis of {len(coordinates)} atoms.")

    for atom_id in atom_ids:
        coordinates[atom_id] = (np.array(coordinates[atom_id]) + np.array(vector)).tolist()

    new_material.set_coordinates(coordinates)
    if use_cartesian_coordinates:
        new_material.to_crystal()
    return new_material


@decorator_convert_supercell_matrix_2x2_to_3x3
def supercell(material: MaterialWithBuildMetadata, supercell_matrix) -> MaterialWithBuildMetadata:
    atoms = to_ase(material)

    supercell_atoms = ase_make_supercell(atoms, supercell_matrix)
    # ASE make_supercell drops atoms.constraints; repeat them over its copies, which it lists cell by cell.
    copies = len(supercell_atoms) // len(atoms)
    supercell_atoms.set_constraint([constraint.repeat((copies, 1, 1), len(atoms)) for constraint in atoms.constraints])
    material_config = from_ase(supercell_atoms)
    # ASE make_supercell drops atoms.info; merge prior build/boundaryConditions when present.
    source_metadata = material.to_dict().get("metadata") or {}
    if source_metadata:
        material_config["metadata"] = {**material_config.get("metadata", {}), **source_metadata}
    new_material = MaterialWithBuildMetadata.create(material_config)
    new_material.name = material.name
    return new_material


def edit_cell(material: Material, lattice_vectors=None) -> MaterialWithBuildMetadata:
    new_material = material.clone()
    if lattice_vectors is not None:
        new_material.set_lattice_vectors(
            lattice_vector1=lattice_vectors[0], lattice_vector2=lattice_vectors[1], lattice_vector3=lattice_vectors[2]
        )
    wrapped_material = wrap_to_unit_cell(new_material)
    return wrapped_material


def strain(material: Material, strain_matrix: Matrix3x3Schema) -> Material:
    """
    Applies a strain to the material by modifying its lattice vectors while keeping the basis in crystal coordinates.
    """
    if not isinstance(strain_matrix, Matrix3x3Schema):
        raise ValueError("strain_matrix must be an instance of Matrix3x3Schema")

    strain_matrix_np = np.array([row.root for row in strain_matrix.root])
    lattice_vectors_np = np.array(material.lattice.vector_arrays)
    new_lattice_vectors_np = lattice_vectors_np @ strain_matrix_np
    new_lattice_vectors = new_lattice_vectors_np.tolist()

    new_material = material.clone()

    original_crystal_coords = new_material.basis.coordinates.values

    new_material.set_lattice_vectors_from_array(new_lattice_vectors)
    new_material.basis.coordinates.values = original_crystal_coords

    return new_material


def perturb(
    material: Material, perturbation_function: FunctionHolder, use_cartesian_coordinates: bool = False
) -> Material:
    """
    Applies a small delta perturbation to a each atom in the material. Lattice vectors are not modified.

    Args:
        material: The input Material instance containing coordinates.
        perturbation_function: A PerturbationFunctionHolder that defines
                     a function f(x,y,z) -> float (or vector) and
                     optional transform_coordinates behavior.
        use_cartesian_coordinates: If True, the perturbation is applied in Cartesian coordinates.
                                   If False, the perturbation is applied in crystal coordinates.

    Returns:
        A new Material with perturbed coordinates.
    """
    new_material = material.clone()
    if use_cartesian_coordinates:
        new_material.to_cartesian()
    original_coordinates = new_material.basis.coordinates.values
    perturbed_coordinates: List[List[float]] = []

    for coordinate in original_coordinates:
        displacement = perturbation_function.apply_function(coordinate, material=new_material)

        if isinstance(displacement, (list, tuple, np.ndarray)):
            delta = np.array(displacement)
        else:
            delta = np.array([0.0, 0.0, displacement])

        new_coordinate = np.array(coordinate) + delta
        perturbed_coordinates.append(new_coordinate.tolist())

    new_material.set_coordinates(perturbed_coordinates)
    if use_cartesian_coordinates:
        new_material.to_crystal()
    return new_material


def rotate(material: Material, axis: List[int], angle: float, wrap: bool = True) -> Material:
    """
    Rotate the basis of the material relative to the lattice.
    This operation breaks symmetry and does not modify lattice vectors.

    Args:
        material (Material): The material to rotate.
        axis (List[int]): The axis to rotate around, expressed as [x, y, z].
        angle (float): The angle of rotation in degrees.
        wrap (bool): Whether to wrap the material to the unit cell.
    Returns:
        Atoms: The rotated material.
    """
    new_material = material.clone()
    original_is_in_cartesian_units = new_material.basis.is_in_cartesian_units
    new_material.to_crystal()
    atoms = to_ase(new_material)
    atoms.rotate(v=axis, a=angle, center="COU", rotate_cell=False)
    if wrap:
        atoms.wrap()
    new_material = MaterialWithBuildMetadata.create(from_ase(atoms))
    if original_is_in_cartesian_units:
        new_material.to_cartesian()
    return new_material


def mirror(material: Material, axis: AxisEnum) -> MaterialWithBuildMetadata:
    """
    Reflect the basis across the plane of the two lattice vectors other than axis, in the same cell.

    The reflection is R = I − 2 n nᵀ in Cartesian coordinates, n the unit normal of the plane, and M = L R L⁻¹ in
    crystal coordinates (f' = f M), L the lattice vectors as rows. The cell maps onto itself when M is an integer
    matrix, the plane being a mirror plane of the lattice; otherwise a ValueError is raised.

    Args:
        material (Material): The material to mirror.
        axis (AxisEnum): The lattice vector not in the mirror plane.
    Returns:
        MaterialWithBuildMetadata: The mirrored material.
    """
    lattice_vectors = np.array(material.lattice.vector_arrays)
    normal = np.cross(*np.delete(lattice_vectors, AXIS_TO_INDEX_MAP[axis.value], axis=0))
    normal /= np.linalg.norm(normal)
    matrix = lattice_vectors @ (np.eye(3) - 2 * np.outer(normal, normal)) @ np.linalg.inv(lattice_vectors)
    if not np.allclose(matrix, np.round(matrix), atol=INTEGER_MATRIX_TOLERANCE):
        raise ValueError(
            f"The plane of the lattice vectors other than {axis.value} is not a mirror plane of {material.name}."
        )
    new_material = material.clone()
    new_material.basis.transform_by_matrix(np.round(matrix).tolist())
    return wrap_to_unit_cell(new_material)
