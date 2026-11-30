import { ArrayWithIds } from "@mat3ra/code";
import {
    AtomicPropertiesSchema,
    AtomicPropertySchema,
    ProtoPropertyEnum,
} from "@mat3ra/esse/dist/js/types";

import { AtomicConstraints } from "../constraints/constraints";
import { Labels } from "./labels";

export const ATOMIC_PROPERTY_CLASS_BY_NAME = {
    [ProtoPropertyEnum.atomic_constraints]: AtomicConstraints,
    [ProtoPropertyEnum.atomic_labels]: Labels,
};

/**
 * Per-atom property of a basis: its name and its values, held as the `ArrayWithIds` class for that name.
 */
export class AtomicProperty implements AtomicPropertySchema {
    name: AtomicPropertySchema["name"];

    _values: ArrayWithIds<unknown>;

    constructor({ name, values }: AtomicPropertiesSchema[number]) {
        this.name = name;
        this._values = (ATOMIC_PROPERTY_CLASS_BY_NAME[name] as typeof ArrayWithIds).fromObjects(
            values,
        );
    }

    get values(): AtomicPropertySchema["values"] {
        return this._values.toJSON() as AtomicPropertySchema["values"];
    }
}
