import { ProtoPropertyEnum } from "@mat3ra/esse/dist/js/types";
import { expect } from "chai";

import Material from "../../../src/js/Material";
import { FeOStandata, Graphene, Na4Cl4, Silicon } from "../fixtures";

const newBasisXYZ = `Si     0.000000    0.000000    0.000000
Ge     0.250000    0.250000    0.250000
`;

describe("Material", () => {
    it("should return unique elements", () => {
        const material = new Material(Na4Cl4);
        expect(material.uniqueElements).to.have.same.members(["Na", "Cl"]);
    });

    it("should return cloned material", () => {
        const material = new Material(Silicon);
        const clonedMaterial = material.clone();
        clonedMaterial.setBasis(newBasisXYZ, "xyz", clonedMaterial.getBasis().units);
        expect(clonedMaterial.getBasis().elements).to.have.lengthOf(2);
    });

    it("defaults missing metadata to empty object", () => {
        const material = new Material({
            name: Silicon.name,
            basis: Silicon.basis,
            lattice: Silicon.lattice,
        });
        expect(material.metadata).to.deep.equal({});
        expect(material.toJSON().metadata).to.deep.equal({});
    });

    describe("toJSON variants", () => {
        const material = new Material(Silicon);

        it("toJSONPure omits hash and basis.atomic_properties", () => {
            const json = material.toJSONPure();
            expect(json).to.not.have.property("hash");
            expect(json).to.not.have.property("scaledHash");
            expect(json.basis).to.not.have.property("atomic_properties");
            expect(json.name).to.equal(Silicon.name);
        });

        it("toJSONEnhanced includes basis.atomic_properties and omits hash", () => {
            const json = material.toJSONEnhanced();
            expect(json).to.not.have.property("hash");
            expect(json).to.not.have.property("scaledHash");
            expect(json.basis).to.have.property("atomic_properties").that.is.an("array");
        });

        it("toJSONHashed includes hash and omits basis.atomic_properties", () => {
            const json = material.toJSONHashed();
            expect(json.hash).to.be.a("string");
            expect(json.hash.length).to.be.greaterThan(0);
            expect(json.basis).to.not.have.property("atomic_properties");
        });

        it("toJSONEnhancedHashed includes hash and basis.atomic_properties", () => {
            const json = material.toJSONEnhancedHashed();
            expect(json.hash).to.be.a("string");
            expect(json.hash.length).to.be.greaterThan(0);
            expect(json.basis.atomic_properties).to.be.an("array");
        });

        it("toJSON equals toJSONEnhancedHashed", () => {
            expect(material.toJSON()).to.deep.equal(material.toJSONEnhancedHashed());
        });
    });

    it("getBasisAsXyz includes atomic constraints via toJSONEnhanced", () => {
        const material = new Material({
            name: "Li-with-constraints",
            basis: {
                elements: [
                    { id: 0, value: "Li" },
                    { id: 1, value: "Li" },
                ],
                coordinates: [
                    { id: 0, value: [0, 0, 0] },
                    { id: 1, value: [0.25, 0.25, 0.25] },
                ],
                units: "crystal",
                atomic_properties: [
                    {
                        name: ProtoPropertyEnum.atomic_constraints,
                        values: [
                            { id: 0, value: [true, true, false] },
                            { id: 1, value: [true, true, true] },
                        ],
                    },
                ],
            },
            lattice: Silicon.lattice,
        });

        const xyz = material.getBasisAsXyz();
        expect(xyz).to.match(/Li\s+0\.000000\s+0\.000000\s+0\.000000\s+1\s+1\s+0/);
        expect(xyz).to.match(/Li\s+0\.250000\s+0\.250000\s+0\.250000\s+1\s+1\s+1/);
        // Regression: toJSONPure strips constraints — must not be used for XYZ display.
        expect(material.toJSONPure().basis).to.not.have.property("atomic_properties");
    });

    describe("calculateHash", () => {
        [
            { name: "Silicon", fixture: Silicon },
            { name: "Graphene", fixture: Graphene },
        ].forEach(({ name, fixture }) => {
            it(`should match expected hash for ${name}`, () => {
                const material = new Material(fixture);
                expect(material.calculateHash()).to.equal(fixture.hash);
                expect(material.scaledHash).to.equal(fixture.scaledHash);
            });
        });

        it("should match expected hash for FeO (standata)", () => {
            // eslint-disable-next-line global-require, @typescript-eslint/no-var-requires
            const expectedHashes = require("../../fixtures/hashes.json");
            const material = new Material(FeOStandata);
            expect(material.calculateHash()).to.equal(expectedHashes.FeO.hash);
            // scaledHash is stored on schema; standata config may omit it — match main's computed getter.
            expect(material.calculateHash("", true)).to.equal(expectedHashes.FeO.scaledHash);
        });

        [
            { coordinate: 0.999998, equivalentCoordinate: 0 },
            { coordinate: -1e-6, equivalentCoordinate: 0 },
            { coordinate: 0.0006, equivalentCoordinate: 0.0014 },
            { coordinate: 0.5015, equivalentCoordinate: 0.502 },
            { coordinate: 1.234, equivalentCoordinate: 0.234 },
        ].forEach(({ coordinate, equivalentCoordinate }) => {
            it(`rounds coordinate ${coordinate} as ${equivalentCoordinate} in the hash`, () => {
                const [material, reference] = [coordinate, equivalentCoordinate].map(
                    (value) =>
                        new Material({
                            ...Silicon,
                            basis: {
                                ...Silicon.basis,
                                coordinates: [
                                    { id: 0, value: [value, 0, 0] },
                                    Silicon.basis.coordinates[1],
                                ],
                            },
                        }),
                );
                expect(material.calculateHash()).to.equal(reference.calculateHash());
            });
        });

        [
            { coordinate: [0.999, -0.999, 1.0], standardCoordinate: [0.999, 0.001, 0] },
            { coordinate: [0.0006, 0, 0], standardCoordinate: [0.0006, 0, 0] },
            { coordinate: [0.9996, 0, 0], standardCoordinate: [0.9996, 0, 0] },
            { coordinate: [-2.0005, 0, 0], standardCoordinate: [0.9995, 0, 0] },
            { coordinate: [-1e-10, 0.9999999996, 0], standardCoordinate: [0, 0, 0] },
        ].forEach(({ coordinate, standardCoordinate }) => {
            it(`stores coordinate ${coordinate} as ${standardCoordinate} with the same hash`, () => {
                const material = new Material({
                    ...Silicon,
                    basis: {
                        ...Silicon.basis,
                        coordinates: [
                            { id: 0, value: coordinate as [number, number, number] },
                            Silicon.basis.coordinates[1],
                        ],
                    },
                });
                const standardBasis = material.getBasis().standardRepresentation;
                const stored = new Material({ ...Silicon, basis: standardBasis });
                expect(standardBasis.coordinates[0].value).to.deep.equal(standardCoordinate);
                expect(stored.calculateHash()).to.equal(material.calculateHash());
            });
        });

        it("should match expected hash for Silicon with labels", () => {
            const values = [0, 1].map((value, id) => ({ id, value }));
            const material = new Material({
                ...Silicon,
                basis: {
                    ...Silicon.basis,
                    atomic_properties: [{ name: ProtoPropertyEnum.atomic_labels, values }],
                },
            });
            // eslint-disable-next-line global-require, @typescript-eslint/no-var-requires
            const expectedHashes = require("../../fixtures/hashes.json");
            expect(material.calculateHash()).to.equal(expectedHashes.SiliconWithLabels.hash);
        });

        it("stores InChI hash for non-periodic materials when InChI is present", () => {
            // MD5 of the InChI string — same contract as web-app MolView upload.
            const inchi =
                "1S/C8H18N4O2/c1-10-4-9-6-5(10)7(13)12(3)8(14)11(6)2/h5-9,13-14H,4H2,1-3H3";
            const expectedInchiHash = "b3680772bb4f0cba602788d519531914";

            const material = new Material({
                name: "non-periodic-inchi",
                isNonPeriodic: true,
                basis: Silicon.basis,
                lattice: Silicon.lattice,
                derivedProperties: [{ name: "inchi", value: inchi }],
            });

            expect(material.isNonPeriodic).to.equal(true);
            expect(material.getInchiStringForHash()).to.equal(inchi);
            expect(material.calculateHash()).to.equal(expectedInchiHash);
            expect(material.hash).to.equal(expectedInchiHash);

            const geometricHashWithBypass = material.calculateHash("", false, true);
            material.lattice = { ...material.lattice };
            expect(material.hash).to.equal(expectedInchiHash);
            expect(material.hash).to.not.equal(geometricHashWithBypass);
        });

        it("uses geometric hash when non-periodic but InChI is not derived yet", () => {
            // Designer toggle sets isNonPeriodic then scales lattice before butler adds InChI.
            const material = new Material({
                name: "non-periodic-no-inchi",
                isNonPeriodic: true,
                basis: Silicon.basis,
                lattice: Silicon.lattice,
            });

            const expectedGeometricHash = material.calculateHash("", false, true);
            expect(material.hash).to.equal(expectedGeometricHash);
            expect(() => material.calculateHash()).to.throw(/Missing InChI/);

            material.lattice = { ...material.lattice };
            expect(material.hash).to.equal(material.calculateHash("", false, true));
        });
    });
});
