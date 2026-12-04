import numpy as np
import pytest
from ase import Atoms
from ase.build import make_supercell, molecule
from ase.calculators.emt import EMT
from ase.constraints import FixAtoms, FixCartesian
from ase.optimize import BFGS
from mat3ra.made.basis import Basis
from mat3ra.made.material import Material
from mat3ra.made.tools.convert import from_ase, from_poscar, from_pymatgen, to_ase, to_poscar, to_pymatgen
from mat3ra.made.tools.convert.utils import DEFAULT_NON_PERIODIC_MIN_LATTICE_SIZE, calculate_padded_cell_simple_cubic
from mat3ra.made.utils import map_array_to_array_with_id_value
from mat3ra.utils import assertion as assertion_utils
from pymatgen.core.structure import Element, Lattice, Structure

from .fixtures.bulk import (
    BULK_FeSe_LABELS,
    BULK_FeSe_LABELS_WITH_ZERO,
    BULK_FeSe_WITH_ID_GAP,
    BULK_FeSe_WITH_LABELS,
    BULK_FeSe_WITH_LABELS_WITH_ZERO,
    BULK_Hf2O_MCL,
    BULK_Si_PRIMITIVE,
)
from .fixtures.interface.zsl import GRAPHENE_NICKEL_INTERFACE_AXIS_CONSTRAINED, GRAPHENE_NICKEL_INTERFACE_CONSTRAINED
from .fixtures.monolayer import GRAPHENE
from .fixtures.thrid_party.ase_atoms import (
    ASE_MOLECULE_H2O,
    BULK_SI_LABELS,
    BULK_SI_LATTICE_A,
    BULK_SI_LATTICE_ALPHA,
    ASE_BULK_Si,
)

PYMATGEN_LATTICE = Lattice.from_parameters(a=3.84, b=3.84, c=3.84, alpha=120, beta=90, gamma=60)
PYMATGEN_STRUCTURE = Structure(PYMATGEN_LATTICE, ["Si", "Si"], [[0, 0, 0], [0.75, 0.5, 0.75]])
PYMATGEN_STRUCTURE_WITH_CIF_LABELS = Structure(
    PYMATGEN_LATTICE, ["Si", "Si"], [[0, 0, 0], [0.75, 0.5, 0.75]], labels=["Si1", "Si2"]
)
# Si mp-149's standard primitive as spglib returns it: one coordinate one ulp below 1
PYMATGEN_STRUCTURE_Si_PRIMITIVE = Structure(
    Lattice.from_parameters(a=3.849279, b=3.849279, c=3.849279, alpha=60, beta=60, gamma=60),
    ["Si", "Si"],
    [[0.25, 0.25, 0.25], [0.0, 0.0, 0.9999999999999999]],
)

POSCAR_CONTENT = """Si2
1.0
   3.3489202364344242    0.0000000000000000    1.9335000000000004
   1.1163067454781415    3.1573922784475164    1.9335000000000004
   0.0000000000000000    0.0000000000000000    3.8670000000000000
Si
2
direct
   0.0000000000000000    0.0000000000000000    0.0000000000000000 Si
   0.2500000000000000    0.2500000000000000    0.2500000000000000 Si
"""

# to_poscar writes the lattice vectors rounded to 9 decimals.
POSCAR_CONTENT_STORED = """Si2
1.0
   3.3489202360000001    0.0000000000000000    1.9335000000000000
   1.1163067449999999    3.1573922780000001    1.9335000000000000
   0.0000000000000000    0.0000000000000000    3.8670000000000000
Si
2
direct
   0.0000000000000000    0.0000000000000000    0.0000000000000000 Si
   0.2500000000000000    0.2500000000000000    0.2500000000000000 Si
"""


@pytest.mark.parametrize(
    "material_config, expected_lattice_params, expected_species, expected_frac_coords, expected_labels",
    [
        (
            Material.__default_config__,
            {"a": 3.867, "b": 3.867, "c": 3.867, "alpha": 60, "beta": 60, "gamma": 60},
            [Element("Si"), Element("Si")],
            [[0.0, 0.0, 0.0], [0.25, 0.25, 0.25]],
            ["Si", "Si"],
        ),
        (
            GRAPHENE,
            {"a": 2.467291, "b": 2.467291, "c": 20.0, "alpha": 90, "beta": 90, "gamma": 120},
            [Element("C"), Element("C")],
            [[0.0, 0.0, 0.0], [0.333333, 0.666667, 0.0]],
            ["C", "C"],
        ),
    ],
)
@pytest.mark.parametrize("use_cartesian_coordinates", [False, True])
def test_to_pymatgen(
    material_config,
    expected_lattice_params,
    expected_species,
    expected_frac_coords,
    expected_labels,
    use_cartesian_coordinates,
):
    material = Material.create(material_config)
    if use_cartesian_coordinates:
        material.to_cartesian()
    structure = to_pymatgen(material)
    assert isinstance(structure, Structure)
    assert np.allclose(structure.lattice.parameters, tuple(expected_lattice_params.values()), atol=1e-6)
    assert structure.species == expected_species
    assert structure.labels == expected_labels
    assert np.allclose(structure.frac_coords, expected_frac_coords, atol=1e-6)

    structure_to_poscar_str = structure.to(fmt="poscar")
    material_to_poscar_str = to_poscar(material)
    assert structure_to_poscar_str == material_to_poscar_str


@pytest.mark.parametrize("structure", [PYMATGEN_STRUCTURE, PYMATGEN_STRUCTURE_WITH_CIF_LABELS])
def test_from_pymatgen(structure):
    material_data = from_pymatgen(structure)
    converted_material = Material.create(material_data)
    assert converted_material.lattice.a == 3.84
    assert converted_material.lattice.alpha == 120
    assert material_data["basis"]["elements"] == [{"id": 0, "value": "Si"}, {"id": 1, "value": "Si"}]
    assert Basis(**material_data["basis"]).labels.to_dict() == []

    default_material = Material.create_default()
    assertion_utils.assert_deep_almost_equal(converted_material, default_material)


@pytest.mark.parametrize(
    "structure, expected_coordinates",
    [
        (
            PYMATGEN_STRUCTURE_Si_PRIMITIVE,
            [{"id": 0, "value": [0.25, 0.25, 0.25]}, {"id": 1, "value": [0.0, 0.0, 0.0]}],
        ),
        (
            Structure(PYMATGEN_LATTICE, ["Si", "Si"], [[0, 0, 0], [0.0, 0.0, 1.05]]),
            [{"id": 0, "value": [0.0, 0.0, 0.0]}, {"id": 1, "value": [0.0, 0.0, 1.05]}],
        ),
    ],
)
def test_from_pymatgen_coordinates(structure, expected_coordinates):
    assert Material(**from_pymatgen(structure)).to_dict()["basis"]["coordinates"] == expected_coordinates


@pytest.mark.parametrize(
    "material_config, expected_lattice_parameters",
    [
        (BULK_Si_PRIMITIVE, [3.867, 3.867, 3.867, 60.0, 60.0, 60.0]),
        (GRAPHENE, [2.467291, 2.467291, 20.0, 90.0, 90.0, 120.0]),
        (BULK_Hf2O_MCL, [5.142319, 5.195148, 5.326038, 90.0, 99.6745, 90.0]),
    ],
)
def test_from_pymatgen_lattice_parameters(material_config, expected_lattice_parameters):
    lattice = Material.create(from_pymatgen(to_pymatgen(Material.create(material_config)))).lattice.to_dict()
    assert [lattice[name] for name in ["a", "b", "c", "alpha", "beta", "gamma"]] == expected_lattice_parameters


def test_to_poscar():
    material = Material.create_default()
    poscar = to_poscar(material)
    assert poscar == POSCAR_CONTENT_STORED


def test_from_poscar():
    lattice = Material.create(from_poscar(POSCAR_CONTENT)).lattice
    assert lattice.a == 3.867
    assert lattice.alpha == 60


@pytest.mark.parametrize(
    "labels, expected_tags",
    [([0, 1], [0, 1]), ([], [0, 0])],
)
def test_to_ase(labels, expected_tags):
    material = Material.create_default()
    material.set_labels_from_list(labels)
    ase_atoms = to_ase(material)
    assert isinstance(ase_atoms, Atoms)
    assert np.allclose(
        ase_atoms.get_cell().tolist(),
        [
            [3.3489202364344242, 0.0, 1.9335000000000004],
            [1.1163067454781415, 3.1573922784475164, 1.9335000000000004],
            [0.0, 0.0, 3.8670000000000000],
        ],
    )
    assert ase_atoms.get_chemical_symbols() == ["Si", "Si"]
    assert np.allclose(ase_atoms.get_scaled_positions().tolist(), [[0.0, 0.0, 0.0], [0.25, 0.25, 0.25]])
    assert ase_atoms.get_tags().tolist() == expected_tags


@pytest.mark.parametrize(
    "ase_atoms, expected_lattice_a, expected_lattice_alpha, expected_labels,"
    + " expected_is_non_periodic, expected_lattice_type",
    [
        (
            ASE_BULK_Si,
            BULK_SI_LATTICE_A,
            BULK_SI_LATTICE_ALPHA,
            BULK_SI_LABELS,
            False,
            None,
        ),
        (
            ASE_MOLECULE_H2O,
            None,
            None,
            [],
            True,
            "CUB",
        ),
    ],
)
def test_from_ase(
    ase_atoms,
    expected_lattice_a,
    expected_lattice_alpha,
    expected_labels,
    expected_is_non_periodic,
    expected_lattice_type,
):
    material_data = from_ase(ase_atoms)
    if expected_lattice_a is not None:
        assertion_utils.assert_almost_equal_numbers(material_data["lattice"]["a"], expected_lattice_a, atol=1e-4)
    if expected_lattice_alpha is not None:
        assert Material.create(material_data).lattice.alpha == expected_lattice_alpha
    assert Basis(**material_data["basis"]).labels.to_dict() == expected_labels
    assert material_data["isNonPeriodic"] == expected_is_non_periodic
    if expected_lattice_type is not None:
        assert material_data["lattice"]["type"] == expected_lattice_type


FESE_WITH_ID_GAP_LABELS = [{"id": 0, "value": 1}, {"id": 2, "value": 2}]
IDENTITY_MATRIX = [[1, 0, 0], [0, 1, 0], [0, 0, 1]]
SUPERCELL_MATRIX_2X1X1 = [[2, 0, 0], [0, 1, 0], [0, 0, 1]]


@pytest.mark.parametrize(
    "material_config", [GRAPHENE_NICKEL_INTERFACE_CONSTRAINED, GRAPHENE_NICKEL_INTERFACE_AXIS_CONSTRAINED]
)
def test_to_ase_from_ase_atomic_properties(material_config):
    material = Material.create(material_config)
    material.basis.remove_atom_by_id(1)
    expected_labels = material.basis.atomic_labels_array
    expected_constraints = material.basis.constraints.to_padded_array_of_values(material.basis.elements.ids, None)
    atoms = to_ase(material)
    atoms.calc = EMT()
    BFGS(atoms).run(steps=2)
    basis = Material.create(from_ase(atoms)).basis
    assert basis.labels.to_dict() == map_array_to_array_with_id_value(expected_labels, remove_none=True)
    assert basis.constraints.to_dict() == map_array_to_array_with_id_value(expected_constraints, remove_none=True)


def test_from_ase_overlapping_constraints():
    atoms = ASE_BULK_Si.copy()
    atoms.set_constraint([FixAtoms([0]), FixCartesian(0, [False, False, True])])
    basis = Basis(**from_ase(atoms)["basis"])
    assert basis.constraints.to_dict() == [{"id": 0, "value": [False, False, False]}]


@pytest.mark.parametrize(
    "material_config, supercell_matrix, expected_tags, expected_labels",
    [
        (BULK_FeSe_WITH_LABELS, IDENTITY_MATRIX, [1, 2, -1, -1], BULK_FeSe_LABELS),
        (BULK_FeSe_WITH_LABELS_WITH_ZERO, IDENTITY_MATRIX, [0, 3, -1, -1], BULK_FeSe_LABELS_WITH_ZERO),
        (BULK_FeSe_WITH_ID_GAP, IDENTITY_MATRIX, [1, -1, 2], FESE_WITH_ID_GAP_LABELS),
        (
            BULK_FeSe_WITH_LABELS,
            SUPERCELL_MATRIX_2X1X1,
            [1, 2, -1, -1, 1, 2, -1, -1],
            [{"id": 0, "value": 1}, {"id": 1, "value": 2}, {"id": 4, "value": 1}, {"id": 5, "value": 2}],
        ),
    ],
)
def test_from_ase_round_trip(material_config, supercell_matrix, expected_tags, expected_labels):
    ase_atoms = make_supercell(to_ase(Material.create(material_config)), supercell_matrix)
    assert ase_atoms.get_tags().tolist() == expected_tags
    assert Basis(**from_ase(ase_atoms)["basis"]).labels.to_dict() == expected_labels


@pytest.mark.parametrize(
    "material_config, supercell_matrix, expected_site_labels, expected_labels",
    [
        (BULK_FeSe_WITH_LABELS, IDENTITY_MATRIX, ["1", "2", "-1", "-1"], BULK_FeSe_LABELS),
        (BULK_FeSe_WITH_LABELS_WITH_ZERO, IDENTITY_MATRIX, ["0", "3", "-1", "-1"], BULK_FeSe_LABELS_WITH_ZERO),
        (BULK_FeSe_WITH_ID_GAP, IDENTITY_MATRIX, ["1", "-1", "2"], FESE_WITH_ID_GAP_LABELS),
        (
            BULK_FeSe_WITH_LABELS,
            SUPERCELL_MATRIX_2X1X1,
            ["1", "1", "2", "2", "-1", "-1", "-1", "-1"],
            [{"id": 0, "value": 1}, {"id": 1, "value": 1}, {"id": 2, "value": 2}, {"id": 3, "value": 2}],
        ),
    ],
)
def test_from_pymatgen_round_trip(material_config, supercell_matrix, expected_site_labels, expected_labels):
    structure = to_pymatgen(Material.create(material_config))
    structure.make_supercell(supercell_matrix)
    assert structure.labels == expected_site_labels
    assert Basis(**from_pymatgen(structure)["basis"]).labels.to_dict() == expected_labels


TOLERANCE = 1e-4

H2_EXPECTED_LATTICE_A = DEFAULT_NON_PERIODIC_MIN_LATTICE_SIZE
O2_EXPECTED_LATTICE_A = 3.7379
H2O_EXPECTED_LATTICE_A = 3.0530
C2H4_EXPECTED_LATTICE_A = 6.1754


@pytest.mark.parametrize(
    "molecule_name, expected_lattice_a",
    [
        ("H2", H2_EXPECTED_LATTICE_A),
        ("O2", O2_EXPECTED_LATTICE_A),
        ("H2O", H2O_EXPECTED_LATTICE_A),
        ("C2H4", C2H4_EXPECTED_LATTICE_A),
    ],
)
def test_calculate_padded_cell_simple_cubic(molecule_name, expected_lattice_a):
    atoms = molecule(molecule_name)
    cell_vectors = calculate_padded_cell_simple_cubic(atoms.get_positions().tolist())
    lattice_a = cell_vectors[0][0]
    assert np.isclose(lattice_a, expected_lattice_a, atol=TOLERANCE)
    assert lattice_a >= DEFAULT_NON_PERIODIC_MIN_LATTICE_SIZE
    assert np.isclose(cell_vectors[0][0], cell_vectors[1][1], atol=TOLERANCE)
    assert np.isclose(cell_vectors[0][0], cell_vectors[2][2], atol=TOLERANCE)
