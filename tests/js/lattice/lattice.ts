import "../setup";

import { LatticeSchema, LatticeVectorsSchema } from "@mat3ra/esse/dist/js/types";
import { Utils } from "@mat3ra/utils";
import { expect } from "chai";

import { Lattice } from "../../../src/js/lattice/lattice";
import { Na4Cl4, Silicon } from "../fixtures";

const { assertDeepAlmostEqual } = Utils.assertion;

describe("Lattice", () => {
    it("should create a lattice", () => {
        const lattice = Lattice.fromConfig(Silicon.lattice);
        expect(lattice).to.be.instanceOf(Lattice);
        expect(lattice.a).to.be.equal(Silicon.lattice.a);
    });
    it("should return lattice type", () => {
        const lattice = new Lattice(Silicon.lattice as LatticeSchema);
        expect(lattice.type).to.be.equal("FCC");
    });

    it("should return lattice cell volume", () => {
        const lattice = new Lattice(Silicon.lattice as LatticeSchema);
        expect(lattice.volume).to.be.almost.equal(40.889096881496656);
    });

    it("should return lattice from vectors", () => {
        const lattice = Lattice.fromVectors(Na4Cl4.lattice.vectors as LatticeVectorsSchema);
        assertDeepAlmostEqual(Na4Cl4.lattice, lattice.toJSON(), ["type"]);
    });

    [
        { type: "FCC", a: 3.849279, b: 3.849279, c: 3.849279, alpha: 60, beta: 60, gamma: 60 },
        { type: "HEX", a: 2.46, b: 2.46, c: 6.7, alpha: 90, beta: 90, gamma: 120 },
        { type: "MCL", a: 5.150512, b: 5.211634, c: 5.317301, alpha: 90, beta: 99.6745, gamma: 90 },
    ].forEach(({ type, ...latticeParameters }) => {
        it(`should serialize the ${type} lattice parameters it was built from`, () => {
            const vectors = new Lattice({
                ...Lattice.defaultConfig,
                ...latticeParameters,
            }).calculateVectors();
            const { a, b, c, alpha, beta, gamma } = Lattice.fromVectorsArray(vectors).toJSON();
            expect({ a, b, c, alpha, beta, gamma }).to.deep.equal(latticeParameters);
        });
    });

    it("should serialize the vectors of the serialized lattice parameters", () => {
        const json = new Lattice({
            ...Lattice.defaultConfig,
            type: "MCL",
            a: 5.1505123456,
            c: 5.3173014444,
            beta: 99.67453333,
        }).toJSON();
        expect(json.vectors).to.deep.equal(new Lattice(json).vectors.toJSON());
    });

    it("should return lattice type", () => {
        const lattice = new Lattice(Silicon.lattice as LatticeSchema);
        expect(lattice.typeExtended).to.be.equal("FCC");
    });

    it("should return lattice hash string", () => {
        const lattice = new Lattice(Na4Cl4.lattice as LatticeSchema);
        expect(lattice.getHashString()).to.be.equal("5.692;5.692;5.692;90;90;90;");
    });
    // TODO: add more tests
});
