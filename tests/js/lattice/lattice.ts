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
        it(`should hold and serialize the ${type} lattice parameters it was built from`, () => {
            const vectors = new Lattice({
                ...Lattice.defaultConfig,
                ...latticeParameters,
            }).calculateVectors();
            const lattice = Lattice.fromVectorsArray(vectors);
            const { a, b, c, alpha, beta, gamma } = lattice.toJSON();
            expect({ a, b, c, alpha, beta, gamma }).to.deep.equal(latticeParameters);
            expect({
                a: lattice.a,
                b: lattice.b,
                c: lattice.c,
                alpha: lattice.alpha,
                beta: lattice.beta,
                gamma: lattice.gamma,
            }).to.deep.equal(latticeParameters);
        });
    });

    const LATTICE_KEYS = ["a", "b", "c", "alpha", "beta", "gamma"];
    [
        [
            [3.8669756087, 3.8669754955, 3.866975, 59.99999568, 59.99999665, 59.99999186],
            [3.866975, 3.866975, 3.866975, 60, 60, 60],
        ],
        [
            [2.873154707, 2.8731536245, 2.8731529, 90, 90, 90],
            [2.873154, 2.873154, 2.873154, 90, 90, 90],
        ],
        [
            [3.19238514, 3.192384123, 5, 90, 90, 120],
            [3.192385, 3.192385, 5, 90, 90, 120],
        ],
        [
            [4, 5, 6, 89.9999504, 89.9999497, 90],
            [4, 5, 6, 90, 90, 90],
        ],
        [
            [3.0000004, 3.0000006, 6, 90, 90, 90],
            [3, 3, 6, 90, 90, 90],
        ],
        [
            [2.873153, 2.873155, 2.873153, 90, 90, 90],
            [2.873153, 2.873155, 2.873153, 90, 90, 90],
        ],
        [
            [15.186614, 15.186616, 15.186614, 90, 90, 90],
            [15.186614, 15.186616, 15.186614, 90, 90, 90],
        ],
        [
            [5.150512, 5.211634, 5.317301, 90, 99.6745, 90],
            [5.150512, 5.211634, 5.317301, 90, 99.6745, 90],
        ],
    ].forEach(([numbers, expected]) => {
        it(`should round the lattice numbers ${numbers} together to ${expected}`, () => {
            const build = (values: number[]) =>
                new Lattice({
                    ...Lattice.defaultConfig,
                    ...Object.fromEntries(LATTICE_KEYS.map((key, index) => [key, values[index]])),
                });
            const stored = build(numbers);
            expect(LATTICE_KEYS.map((key) => stored[key as "a"])).to.deep.equal(expected);
            const storedAgain = build(expected);
            expect(LATTICE_KEYS.map((key) => storedAgain[key as "a"])).to.deep.equal(expected);
        });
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
