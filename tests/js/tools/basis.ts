import { Utils } from "@mat3ra/utils";

import { Basis } from "../../../src/js/basis/basis";
import { BasisWithAtomicProperties } from "../../../src/js/basis/basis_with_atomic_properties";
import Material from "../../../src/js/Material";
import tools from "../../../src/js/tools";
import {
    H2HFinal,
    H2HImage,
    H2HInitial,
    HBasisAcrossCellBoundary,
    HBasisAcrossCellBoundaryCartesian,
    HBasisAcrossCellBoundaryCartesianRepeated,
    HBasisAcrossCellBoundaryWrapped,
    HBasisAtCellBoundary,
    HBasisNearCellBoundary,
    Si2BasisRepeatedWithLabelAndConstraint,
    Si2BasisWithLabelAndConstraint,
    SiBasisWithIdGap,
    SiBasisWithIdGapDisplaced,
    SiBasisWithIdGapHalfway,
} from "../fixtures";

const { assertDeepAlmostEqual } = Utils.assertion;

describe("Tools:Basis", () => {
    it("should return a repeated basis whose copies keep their atom's label and constraint", () => {
        const basis = new BasisWithAtomicProperties(Si2BasisWithLabelAndConstraint);
        const repeatedBasis = tools.basis.repeat(basis, [2, 1, 1]);
        assertDeepAlmostEqual(
            Si2BasisRepeatedWithLabelAndConstraint.coordinates,
            repeatedBasis.coordinates,
        );
        assertDeepAlmostEqual(
            { atomic_properties: Si2BasisRepeatedWithLabelAndConstraint.atomic_properties },
            repeatedBasis.toJSON(),
        );
    });

    it("should return a repeated cartesian basis whose copies are distinct for an atom outside the cell", () => {
        const repeatedBasis = tools.basis.repeat(
            new Basis(HBasisAcrossCellBoundaryCartesian),
            [2, 1, 1],
        );
        assertDeepAlmostEqual(
            HBasisAcrossCellBoundaryCartesianRepeated.coordinates,
            repeatedBasis.coordinates,
        );
    });

    [
        { title: "", initial: H2HInitial.basis, final: H2HFinal.basis, image: H2HImage.basis },
        {
            title: " keeping atom ids with gaps",
            initial: SiBasisWithIdGap,
            final: SiBasisWithIdGapDisplaced,
            image: SiBasisWithIdGapHalfway,
        },
        {
            title: " across the cell boundary",
            initial: HBasisNearCellBoundary,
            final: HBasisAcrossCellBoundary,
            image: HBasisAtCellBoundary,
        },
        {
            title: " across the cell boundary to a wrapped final position",
            initial: HBasisNearCellBoundary,
            final: HBasisAcrossCellBoundaryWrapped,
            image: HBasisAtCellBoundary,
        },
    ].forEach(({ title, initial, final, image }) => {
        it(`should return interpolated basises${title}`, () => {
            const images = tools.basis.interpolate(new Basis(initial), new Basis(final), 1);
            assertDeepAlmostEqual(image, images[0].toJSON());
        });
    });

    it("should return interpolated basises in the units of the initial basis", () => {
        const [initialBasis, finalBasis, expectedImage] = [H2HInitial, H2HFinal, H2HImage].map(
            (material) => new Material(material).getBasis().toCartesian(),
        );
        const [image] = tools.basis.interpolate(initialBasis, finalBasis, 1);
        assertDeepAlmostEqual(image.coordinates, expectedImage.coordinates);
    });
});
