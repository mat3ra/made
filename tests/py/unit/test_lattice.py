import pytest
from mat3ra.code.vector import RoundedVector3D
from mat3ra.made.lattice import Lattice
from mat3ra.utils import assertion as assertion_utils

DEFAULT_UNITS = Lattice.__units_default__
DEFAULT_TYPE = Lattice.__type_default__


def test_lattice_creation():
    lattice = Lattice(a=2.0, b=3.0, c=4.0)
    assert lattice.a == 2.0
    assert lattice.b == 3.0
    assert lattice.c == 4.0
    assert lattice.alpha == 90.0
    assert lattice.beta == 90.0
    assert lattice.gamma == 90.0
    assert lattice.units == DEFAULT_UNITS
    assert lattice.type == DEFAULT_TYPE


def test_lattice_get_vectors():
    lattice = Lattice(a=2.0, b=3.0, c=4.0)
    expected_vectors = [[2.0, 0.0, 0.0], [0.0, 3.0, 0.0], [0.0, 0.0, 4.0]]
    assert expected_vectors == lattice.vector_arrays_rounded


def test_lattice_vectors_access():
    lattice = Lattice(a=2.0, b=3.0, c=4.0)

    # Test individual vector access
    assert isinstance(lattice.vectors.a, RoundedVector3D)
    assert isinstance(lattice.vectors.b, RoundedVector3D)
    assert isinstance(lattice.vectors.c, RoundedVector3D)

    # Test vector arrays access
    arrays = lattice.vector_arrays
    assert len(arrays) == 3
    assert arrays[0] == lattice.vectors.a
    assert arrays[1] == lattice.vectors.b
    assert arrays[2] == lattice.vectors.c

    # Test get value of vectors, without rounding
    assertion_utils.assert_deep_almost_equal(lattice.vectors.a.root, [2.0, 0.0, 0.0])


def test_lattice_from_vectors():
    lattice = Lattice.from_vectors_array(vectors=[[2.0, 0, 0], [0, 3.0, 0], [0, 0, 4.0]])
    assert lattice.a == 2.0
    assert lattice.b == 3.0
    assert lattice.c == 4.0
    assert lattice.alpha == 90.0
    assert lattice.beta == 90.0
    assert lattice.gamma == 90.0
    assert lattice.units == DEFAULT_UNITS
    assert lattice.type.value == DEFAULT_TYPE
    # Avoid floating point comparison issue
    assertion_utils.assert_deep_almost_equal(lattice.cell_volume, 24.0)
    assert lattice.cell_volume_rounded == 24.0
    assert lattice.vector_arrays_rounded == [[2.0, 0.0, 0.0], [0.0, 3.0, 0.0], [0.0, 0.0, 4.0]]


LATTICE_PARAMETERS_FCC = {"a": 3.849279, "b": 3.849279, "c": 3.849279, "alpha": 60.0, "beta": 60.0, "gamma": 60.0}
LATTICE_PARAMETERS_HEX = {"a": 2.46, "b": 2.46, "c": 6.7, "alpha": 90.0, "beta": 90.0, "gamma": 120.0}
LATTICE_PARAMETERS_MCL = {"a": 5.150512, "b": 5.211634, "c": 5.317301, "alpha": 90.0, "beta": 99.6745, "gamma": 90.0}


@pytest.mark.parametrize("lattice_parameters", [LATTICE_PARAMETERS_FCC, LATTICE_PARAMETERS_HEX, LATTICE_PARAMETERS_MCL])
def test_from_vectors_array(lattice_parameters):
    lattice = Lattice.from_vectors_array(Lattice(**lattice_parameters).calculate_vectors())
    assert {key: getattr(lattice, key) for key in lattice_parameters} == lattice_parameters
    assertion_utils.assert_deep_almost_equal(
        lattice_parameters, lattice.to_dict(exclude=["units", "type"]), rtol=0, atol=0
    )


LATTICE_KEYS = ["a", "b", "c", "alpha", "beta", "gamma"]
ROUNDED_LATTICE_CASES = [
    ([3.8669756087, 3.8669754955, 3.866975, 59.99999568, 59.99999665, 59.99999186], [3.866975] * 3 + [60.0] * 3),
    ([2.873154707, 2.8731536245, 2.8731529, 90, 90, 90], [2.873154] * 3 + [90.0] * 3),
    ([3.19238514, 3.192384123, 5, 90, 90, 120], [3.192385, 3.192385, 5.0, 90.0, 90.0, 120.0]),
    ([4, 5, 6, 89.9999504, 89.9999497, 90], [4.0, 5.0, 6.0, 90.0, 90.0, 90.0]),
    ([3.0000004, 3.0000006, 6, 90, 90, 90], [3.0, 3.0, 6.0, 90.0, 90.0, 90.0]),
    ([2.873153, 2.873155, 2.873153, 90, 90, 90], [2.873153, 2.873155, 2.873153, 90.0, 90.0, 90.0]),
    ([26.475546, 26.475548, 26.475546, 90, 90, 90], [26.475546, 26.475548, 26.475546, 90.0, 90.0, 90.0]),
    ([5.150512, 5.211634, 5.317301, 90, 99.6745, 90], [5.150512, 5.211634, 5.317301, 90.0, 99.6745, 90.0]),
]


@pytest.mark.parametrize("numbers, expected", ROUNDED_LATTICE_CASES)
def test_round_lengths_and_angles(numbers, expected):
    lattice = Lattice(**dict(zip(LATTICE_KEYS, numbers)))
    assert [getattr(lattice, key) for key in LATTICE_KEYS] == expected
    stored_again = Lattice(**dict(zip(LATTICE_KEYS, expected)))
    assert [getattr(stored_again, key) for key in LATTICE_KEYS] == expected


def test_lattice_get_scaled_by_matrix():
    original_lattice = Lattice(a=2.0, b=3.0, c=4.0)
    matrix = [[1.5, 0, 0], [0, 1.5, 0], [0, 0, 0.5]]
    expected_vector_values = [[3.0, 0.0, 0.0], [0.0, 4.5, 0.0], [0.0, 0.0, 2.0]]
    lattice = original_lattice.get_scaled_by_matrix(matrix)
    assert lattice.a == 3.0
    assert lattice.b == 4.5
    assert lattice.c == 2.0
    assert lattice.alpha == pytest.approx(90.0)
    assert lattice.beta == pytest.approx(90.0)
    assert lattice.gamma == pytest.approx(90.0)
    assert lattice.units == DEFAULT_UNITS
    assert lattice.type.value == DEFAULT_TYPE
    assertion_utils.assert_deep_almost_equal(lattice.vector_arrays, expected_vector_values)


def test_reciprocal_vectors():
    lattice = Lattice(a=2.0, b=3.0, c=4.0)
    expected_vectors = [[0.5, 0.0, 0.0], [0.0, 1 / 3, 0.0], [0.0, 0.0, 0.25]]
    assertion_utils.assert_deep_almost_equal(lattice.reciprocal_vectors, expected_vectors)


def test_reciprocal_vector_norms():
    lattice = Lattice(a=2.0, b=3.0, c=4.0)
    expected_norms = [0.5, 1 / 3, 0.25]
    assertion_utils.assert_deep_almost_equal(lattice.reciprocal_vector_norms, expected_norms)


@pytest.mark.parametrize(
    "lattice, expected",
    [
        (Lattice(a=2.0, b=3.0, c=4.0), [1.0, 0.667, 0.5]),
        (Lattice(a=5.43, b=5.43, c=5.43), [1.0, 1.0, 1.0]),
    ],
)
def test_reciprocal_vector_ratios(lattice, expected):
    assert lattice.reciprocal_vector_ratios == expected


@pytest.mark.parametrize(
    "lattice, expected",
    [
        (Lattice(a=1234.5678, b=3.1235, c=10.0, gamma=36.3245), "1234.568;3.124;10;90;90;36.324;"),
    ],
)
def test_get_hash_string(lattice, expected):
    assert lattice.get_hash_string() == expected


# to test: create, calculate_vectors, from_vectors, get_lattice_type, clone
# from_vectors, to_dict, cell, cell_volume, scale_by_matrix, update_from_lattice,
