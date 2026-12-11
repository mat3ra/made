import numpy as np
import pytest
from mat3ra.esse.models.core.primitive.axis_3d_names_enum import AxisEnum
from mat3ra.made.material import Material
from mat3ra.made.tools.analyze.interface.enums import angle_to_supercell_matrix_values_for_hex
from mat3ra.made.tools.analyze.interface.grain_boundary import (
    GrainBoundaryPlanarAnalyzer,
    SymmetricGrainBoundaryLinearAnalyzer,
    SymmetricGrainBoundaryPlanarAnalyzer,
)
from mat3ra.made.tools.analyze.rings import BOND_CUTOFF_FACTOR, RingsAnalyzer
from mat3ra.made.tools.analyze.utils import minimum_image_distances
from mat3ra.made.tools.build.defective_structures.one_dimensional.grain_boundary_linear.helpers import (
    create_grain_boundary_linear,
)
from mat3ra.made.tools.build.defective_structures.one_dimensional.grain_boundary_linear.symmetric.builder import (
    SymmetricGrainBoundaryLinearBuilder,
)
from mat3ra.made.tools.build.defective_structures.one_dimensional.grain_boundary_linear.symmetric.configuration import (
    SymmetricGrainBoundaryLinearConfiguration,
)
from mat3ra.made.tools.build.defective_structures.two_dimensional.grain_boundary_planar.builder import (
    GrainBoundaryPlanarBuilder,
)
from mat3ra.made.tools.build.defective_structures.two_dimensional.grain_boundary_planar.configuration import (
    GrainBoundaryPlanarConfiguration,
)
from mat3ra.made.tools.build.defective_structures.two_dimensional.grain_boundary_planar.helpers import (
    create_grain_boundary_planar,
)
from mat3ra.made.tools.build.defective_structures.two_dimensional.grain_boundary_planar.symmetric.builder import (
    SymmetricGrainBoundaryPlanarBuilder,
)
from mat3ra.made.tools.build.defective_structures.two_dimensional.grain_boundary_planar.symmetric.configuration import (
    SymmetricGrainBoundaryPlanarConfiguration,
)
from mat3ra.made.tools.helpers import create_grain_boundary_linear_symmetric, create_grain_boundary_planar_symmetric
from mat3ra.made.tools.operations.core.unary import mirror
from mat3ra.standata.materials import Materials

from .fixtures.bulk import BULK_Si_CONVENTIONAL
from .fixtures.grain_boundary import GRAIN_BOUNDARY_LINEAR_SI, GRAIN_BOUNDARY_SI_001_011, GRAIN_BOUNDARY_SI_001_011_GH
from .fixtures.grain_boundary_reference import (
    GRAIN_BOUNDARY_CU_LATTICE_CONSTANT,
    GRAIN_BOUNDARY_CU_SIGMA_3_111_1_10,
    GRAIN_BOUNDARY_CU_SIGMA_5_310_001,
)
from .fixtures.monolayer import GRAPHENE
from .utils import OSPlatform, assert_two_entities_deep_almost_equal, get_platform_specific_value


@pytest.mark.parametrize(
    "material_config, phase_1_miller, phase_2_miller, gap, translation_vector, max_area, expected_material_config",
    [
        (
            BULK_Si_CONVENTIONAL,
            (0, 0, 1),
            (0, 1, 1),
            2.0,
            [2.0, 1.0],
            220,
            {
                OSPlatform.DARWIN: GRAIN_BOUNDARY_SI_001_011,
                OSPlatform.OTHER: GRAIN_BOUNDARY_SI_001_011_GH,
            },
        ),
    ],
)
def test_create_grain_boundary_planar(
    material_config, phase_1_miller, phase_2_miller, gap, translation_vector, max_area, expected_material_config
):
    material = Material.create(material_config)

    grain_boundary = create_grain_boundary_planar(
        phase_1_material=material,
        phase_1_miller_indices=phase_1_miller,
        phase_2_miller_indices=phase_2_miller,
        phase_1_thickness=1,
        phase_2_thickness=1,
        translation_vector=translation_vector,
        gap=gap,
        max_area=max_area,
    )

    expected_material_config = get_platform_specific_value(expected_material_config)
    assert_two_entities_deep_almost_equal(grain_boundary, expected_material_config)


@pytest.mark.parametrize(
    "material_config, phase_1_miller, phase_2_miller, gap, translation_vector, max_area, expected_material_config",
    [
        (
            BULK_Si_CONVENTIONAL,
            (0, 0, 1),
            (0, 1, 1),
            2.0,
            [2.0, 1.0],
            220,
            {
                OSPlatform.DARWIN: GRAIN_BOUNDARY_SI_001_011,
                OSPlatform.OTHER: GRAIN_BOUNDARY_SI_001_011_GH,
            },
        ),
    ],
)
def test_grain_boundary_builder(
    material_config, phase_1_miller, phase_2_miller, gap, translation_vector, max_area, expected_material_config
):
    phase_1_material = Material.create(material_config)
    phase_2_material = Material.create(material_config)

    analyzer = GrainBoundaryPlanarAnalyzer(
        phase_1_material=phase_1_material,
        phase_2_material=phase_2_material,
        phase_1_miller_indices=phase_1_miller,
        phase_2_miller_indices=phase_2_miller,
        phase_1_thickness=1,
        phase_2_thickness=1,
        max_area=max_area,
    )

    strained_config = analyzer.get_grain_boundary_configuration_by_match_id(0)

    config = GrainBoundaryPlanarConfiguration.from_parameters(
        phase_1_configuration=strained_config.substrate_configuration,
        phase_2_configuration=strained_config.film_configuration,
        xy_shift=translation_vector,
        gaps=[gap, gap],
    )

    builder = GrainBoundaryPlanarBuilder()
    grain_boundary = builder.get_material(config)

    expected_material_config = get_platform_specific_value(expected_material_config)
    assert_two_entities_deep_almost_equal(grain_boundary, expected_material_config)


@pytest.mark.parametrize(
    "config_params, builder_params_dict, expected_material_config",
    [
        (
            {"film_config": GRAPHENE, "twist_angle": 13.0, "gap": 1.0},
            {
                "max_repetition_int": 5,
                "angle_tolerance": 0.5,
                "return_first_match": True,
            },
            GRAIN_BOUNDARY_LINEAR_SI,
        ),
    ],
)
def test_create_grain_boundary_linear(config_params, builder_params_dict, expected_material_config):
    config_params["film"] = Material.create(config_params.pop("film_config"))
    grain_boundary = create_grain_boundary_linear(
        material=config_params["film"],
        target_angle=config_params["twist_angle"],
        gap=config_params["gap"],
        use_conventional_cell=False,
        **builder_params_dict,
    )

    assert_two_entities_deep_almost_equal(grain_boundary, expected_material_config)


COPPER = Materials.get_by_name_first_match("Copper")
COPPER_LATTICE_CONSTANT = Material.create(COPPER).lattice.a * np.sqrt(2)  # FCC primitive to conventional cubic


def get_maximum_displacement(cartesian_coordinates: np.ndarray, material: Material) -> float:
    """
    The largest distance from a point to its nearest atom of the material, under periodic boundary conditions.
    """
    crystal_material = material.clone()
    crystal_material.to_crystal()
    lattice_vectors = np.array(crystal_material.lattice.vector_arrays)
    points = np.array(cartesian_coordinates) @ np.linalg.inv(lattice_vectors)
    coordinates = np.vstack([points, crystal_material.basis.coordinates.values])
    distances = minimum_image_distances(coordinates, lattice_vectors)[: len(points), len(points) :]
    return distances.min(axis=1).max()


def get_reference_in_builder_frame(reference: dict) -> np.ndarray:
    """
    The published atoms in the builder's frame: scaled to our lattice constant, their (x, y, z) = (normal × axis,
    normal, axis) mapped onto ours (normal, axis, normal × axis), turned 180° about the tilt axis, and shifted in-plane
    so that their lattice site on the boundary lands on the origin, where the builder puts a lattice site of grain 1.
    """
    coordinates = np.array(reference["coordinates"]) * COPPER_LATTICE_CONSTANT / GRAIN_BOUNDARY_CU_LATTICE_CONSTANT
    mapped = np.column_stack([-coordinates[:, 1], coordinates[:, 2], -coordinates[:, 0]])
    lattice_site = mapped[reference["boundary_lattice_site_index"]]
    return mapped - [0.0, lattice_site[1], lattice_site[2]]


@pytest.mark.parametrize(
    "boundary_plane, rotation_axis, reference, maximum_displacement, number_of_atoms_by_periods, angle",
    [
        ([3, 1, 0], [0, 0, 1], GRAIN_BOUNDARY_CU_SIGMA_5_310_001, 0.2, {1: 18, 2: 38}, 36.87),
        ([1, 1, 1], [1, -1, 0], GRAIN_BOUNDARY_CU_SIGMA_3_111_1_10, 0.05, {1: 12, 2: 24}, 109.47),
    ],
)
def test_create_grain_boundary_planar_symmetric(
    boundary_plane, rotation_axis, reference, maximum_displacement, number_of_atoms_by_periods, angle
):
    crystal = Material.create(COPPER)
    for number_of_periods_across, number_of_atoms in number_of_atoms_by_periods.items():
        grain_boundary = create_grain_boundary_planar_symmetric(
            crystal, boundary_plane, rotation_axis, number_of_periods_across=number_of_periods_across
        )
        assert len(grain_boundary.basis.elements.values) == number_of_atoms

    reference_coordinates = get_reference_in_builder_frame(reference)
    assert get_maximum_displacement(reference_coordinates, grain_boundary) <= maximum_displacement

    mirrored_grain_boundary = mirror(grain_boundary, AxisEnum.x)
    mirrored_grain_boundary.to_cartesian()
    assert get_maximum_displacement(mirrored_grain_boundary.basis.coordinates.values, grain_boundary) <= 1e-4

    analyzer = SymmetricGrainBoundaryPlanarAnalyzer(crystal=crystal)
    assert analyzer.get_tilt_angle(boundary_plane, rotation_axis) == pytest.approx(angle, abs=0.01)

    configuration = SymmetricGrainBoundaryPlanarConfiguration(**grain_boundary.metadata.build[-1].configuration)
    rebuilt_grain_boundary = SymmetricGrainBoundaryPlanarBuilder().get_material(configuration)
    assert_two_entities_deep_almost_equal(rebuilt_grain_boundary, grain_boundary)


@pytest.mark.parametrize(
    "crystal_name, boundary_plane, rotation_axis, vacuum, number_of_periods_across",
    [
        ("Copper", [3, 1, 0], [0, 0, 1], 10.0, 2),
        ("Copper", [5, 2, 0], [0, 0, 1], 10.0, 10),
        ("Platinum", [3, 1, 0], [0, 0, 1], 10.0, 1),
    ],
)
def test_create_grain_boundary_planar_symmetric_slab(
    crystal_name, boundary_plane, rotation_axis, vacuum, number_of_periods_across
):
    crystal = Material.create(Materials.get_by_name_first_match(crystal_name))
    grain_boundary = create_grain_boundary_planar_symmetric(
        crystal, boundary_plane, rotation_axis, number_of_periods_across=number_of_periods_across
    )
    slab = create_grain_boundary_planar_symmetric(
        crystal, boundary_plane, vacuum=vacuum, number_of_periods_across=number_of_periods_across
    )

    assert slab.lattice.a == pytest.approx(grain_boundary.lattice.a + vacuum)
    grain_boundary.to_cartesian()
    slab.to_cartesian()
    assert_two_entities_deep_almost_equal(slab.basis, grain_boundary.basis, atol=1e-6)


@pytest.mark.parametrize(
    "rotation_axis, target_angle, expected_boundary_plane, expected_sigma",
    [
        ([0, 0, 1], 36.87, [3, 1, 0], 5),
        ([1, -1, 0], 109.47, [1, 1, 1], 3),
    ],
)
def test_symmetric_grain_boundary_planar_analyzer(rotation_axis, target_angle, expected_boundary_plane, expected_sigma):
    analyzer = SymmetricGrainBoundaryPlanarAnalyzer(
        crystal=Material.create(COPPER), rotation_axis=rotation_axis, target_angle=target_angle
    )
    match_holder = analyzer.match_holders[0]
    assert match_holder.boundary == expected_boundary_plane
    assert match_holder.sigma == expected_sigma


@pytest.mark.parametrize("boundary_plane, expected_sigma", [([3, 3, 3], 3)])
def test_symmetric_grain_boundary_planar_sigma(boundary_plane, expected_sigma):
    assert SymmetricGrainBoundaryPlanarAnalyzer.get_sigma(boundary_plane) == expected_sigma


@pytest.mark.parametrize(
    "crystal_name, boundary_plane, rotation_axis, error_match",
    [("Graphite", [1, 0, 0], None, "cubic"), ("Copper", [3, 1, 0], [0, 1, 1], "does not lie in the boundary plane")],
)
def test_create_grain_boundary_planar_symmetric_refused(crystal_name, boundary_plane, rotation_axis, error_match):
    crystal = Material.create(Materials.get_by_name_first_match(crystal_name))
    with pytest.raises(ValueError, match=error_match):
        create_grain_boundary_planar_symmetric(crystal, boundary_plane, rotation_axis)


GRAPHENE_LAYER = Materials.get_by_name_first_match("Graphene")
HEXAGONAL_BORON_NITRIDE = Materials.get_by_name_first_match("Hexagonal Boron Nitride")
MOLYBDENUM_DISULFIDE = Materials.get_by_name_and_categories("MoS2", "2D")
# The same layer with its atoms listed S, S, Mo: the first two atoms are one column.
MOLYBDENUM_DISULFIDE_SULFUR_FIRST = {
    **MOLYBDENUM_DISULFIDE,
    "basis": {
        **MOLYBDENUM_DISULFIDE["basis"],
        "elements": MOLYBDENUM_DISULFIDE["basis"]["elements"][::-1],
        "coordinates": MOLYBDENUM_DISULFIDE["basis"]["coordinates"][::-1],
    },
}
BOND_LENGTH_TOLERANCE = 0.1
FIVE_SEVEN: list = [("5|7", {}), ("5|7", {})]
FOUR_EIGHT: list = [("4|8", {}), ("4|8", {})]


@pytest.mark.parametrize(
    "layer, boundary_vector, core, homo_bonds, angle, rings_by_line",
    [
        (GRAPHENE_LAYER, [2, 1], "5|7", "alternating", 21.79, FIVE_SEVEN),
        (GRAPHENE_LAYER, [4, 3], "5|7", "alternating", 9.43, FIVE_SEVEN),
        (HEXAGONAL_BORON_NITRIDE, [3, 1], "5|7", "alternating", 32.20, [("5|5|7|7", {"B": 1, "N": 1})] * 2),
        (HEXAGONAL_BORON_NITRIDE, [3, 2], "5|7", "alternating", 13.17, [("5|7", {"B": 2, "N": 2})] * 2),
        (HEXAGONAL_BORON_NITRIDE, [4, 1], "5|7", "alternating", 38.21, [("5|5|7|7", {"B": 1, "N": 1})] * 2),
        (HEXAGONAL_BORON_NITRIDE, [5, 2], "5|7", "alternating", 27.80, [("5|5|5|7|7|7", {"B": 2, "N": 2})] * 2),
        (HEXAGONAL_BORON_NITRIDE, [2, 1], "5|7", "polar", 21.79, [("5|7", {"B": 1}), ("5|7", {"N": 1})]),
        (MOLYBDENUM_DISULFIDE_SULFUR_FIRST, [2, 1], "5|7", "polar", 21.79, [("5|7", {"S": 1}), ("5|7", {"Mo": 1})]),
        (HEXAGONAL_BORON_NITRIDE, [3, 1], "4|8", "alternating", 32.20, FOUR_EIGHT),
        (HEXAGONAL_BORON_NITRIDE, [1, 1], "4|8", "alternating", 0.0, FOUR_EIGHT),
        (HEXAGONAL_BORON_NITRIDE, [4, 1], "4|8", "alternating", 38.21, FOUR_EIGHT),
        (HEXAGONAL_BORON_NITRIDE, [6, 1], "4|8", "alternating", 44.82, FOUR_EIGHT),
    ],
)
def test_create_grain_boundary_linear_symmetric(layer, boundary_vector, core, homo_bonds, angle, rings_by_line):
    material = Material.create(layer)
    bond_length = SymmetricGrainBoundaryLinearAnalyzer.get_bond_length(material)
    grain_boundary = create_grain_boundary_linear_symmetric(material, boundary_vector, core=core, homo_bonds=homo_bonds)

    assert SymmetricGrainBoundaryLinearAnalyzer.get_tilt_angle(boundary_vector) == pytest.approx(angle, abs=0.01)
    elements, layer_elements = grain_boundary.basis.elements.values, material.basis.elements.values
    assert sorted(elements) == sorted(layer_elements * (len(elements) // len(layer_elements)))
    rings_analyzer = RingsAnalyzer(material=grain_boundary)
    first, _, bond_vectors = rings_analyzer.get_bond_half_edges(BOND_CUTOFF_FACTOR * bond_length)
    assert np.all(np.bincount(first) == 3)
    assert np.allclose(np.linalg.norm(bond_vectors, axis=1), bond_length, rtol=BOND_LENGTH_TOLERANCE, atol=0)
    assert rings_analyzer.get_defect_rings_and_homo_bonds_by_line(bond_length) == rings_by_line

    configuration = SymmetricGrainBoundaryLinearConfiguration(**grain_boundary.metadata.build[-1].configuration)
    rebuilt_grain_boundary = SymmetricGrainBoundaryLinearBuilder().get_material(configuration)
    assert_two_entities_deep_almost_equal(rebuilt_grain_boundary, grain_boundary)


@pytest.mark.parametrize(
    "layer, target_angle, expected_boundary_vectors",
    [
        (GRAPHENE_LAYER, angle_to_supercell_matrix_values_for_hex[1]["angle"], [[2, 1]]),
        (HEXAGONAL_BORON_NITRIDE, 32.20, [[3, 1]]),
        (HEXAGONAL_BORON_NITRIDE, 60.0, []),
    ],
)
def test_symmetric_grain_boundary_linear_analyzer(layer, target_angle, expected_boundary_vectors):
    analyzer = SymmetricGrainBoundaryLinearAnalyzer(layer=Material.create(layer), target_angle=target_angle)
    assert [match_holder.boundary for match_holder in analyzer.match_holders] == expected_boundary_vectors


@pytest.mark.parametrize(
    "layer, boundary_vector, core, error_match",
    [
        (HEXAGONAL_BORON_NITRIDE, [3, 1], "4|6", "\\[3, 1\\] gives a 4\\|6 core"),
        (HEXAGONAL_BORON_NITRIDE, [2, 2], "5|7", "gcd"),
        (HEXAGONAL_BORON_NITRIDE, [1, 1], "5|7", "0° tilt"),
        (Materials.get_by_name_first_match("Molybdenum Disulfide"), [2, 1], "5|7", "hexagonal layer"),
    ],
)
def test_create_grain_boundary_linear_symmetric_refused(layer, boundary_vector, core, error_match):
    with pytest.raises(ValueError, match=error_match):
        create_grain_boundary_linear_symmetric(Material.create(layer), boundary_vector, core=core)


@pytest.mark.parametrize(
    "create_grain_boundary, crystal, boundary",
    [
        (create_grain_boundary_planar_symmetric, COPPER, [3, 1, 0]),
        (create_grain_boundary_linear_symmetric, HEXAGONAL_BORON_NITRIDE, [3, 1]),
    ],
)
def test_grain_boundary_symmetric_labels(create_grain_boundary, crystal, boundary):
    grain_boundary = create_grain_boundary(Material.create(crystal), boundary)
    grain_boundary.to_crystal()
    across = np.round(np.array(grain_boundary.basis.coordinates.values)[:, 0], 6) % 1.0
    off_boundary = across % 0.5 > 0
    labels = np.array(grain_boundary.basis.labels.values)
    assert labels[off_boundary].tolist() == (across[off_boundary] > 0.5).astype(int).tolist()
