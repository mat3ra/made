import { AtomicPropertiesSchema } from "@mat3ra/esse/dist/js/types";

import { ATOMIC_PROPERTY_CLASS_BY_NAME, AtomicProperty } from "./atomic_property";

type AtomicPropertyValuesByName = {
    [Name in keyof typeof ATOMIC_PROPERTY_CLASS_BY_NAME]: InstanceType<
        (typeof ATOMIC_PROPERTY_CLASS_BY_NAME)[Name]
    >;
};

/**
 * Per-atom properties of a basis, each keyed by atom id and stored under its proto-property name.
 */
export class AtomicProperties {
    readonly properties: AtomicProperty[];

    readonly propertyMapByName: Record<string, AtomicProperty>;

    /**
     * @param properties - the ESSE list of `{ name, values }` entries.
     */
    constructor(properties: AtomicPropertiesSchema = []) {
        this.properties = (
            Object.keys(ATOMIC_PROPERTY_CLASS_BY_NAME) as (keyof AtomicPropertyValuesByName)[]
        ).map(
            (name) =>
                new AtomicProperty(
                    properties.find((property) => property.name === name) ?? { name, values: [] },
                ),
        );
        this.propertyMapByName = Object.fromEntries(
            this.properties.map((item) => [item.name, item]),
        );
    }

    /**
     * Returns the stored property, so that changes made to it are kept.
     */
    getByName<Name extends keyof AtomicPropertyValuesByName>(
        name: Name,
    ): AtomicPropertyValuesByName[Name] {
        return this.propertyMapByName[name]._values as AtomicPropertyValuesByName[Name];
    }

    setByName<Name extends keyof AtomicPropertyValuesByName>(
        name: Name,
        values: AtomicPropertyValuesByName[Name],
    ) {
        this.propertyMapByName[name]._values = values;
    }

    /**
     * Returns the ESSE list; properties with no values are left out.
     */
    toJSON(): AtomicPropertiesSchema {
        return this.properties
            .filter(({ _values }) => _values.values.length)
            .map(({ name, _values }) => ({
                name,
                values: _values.toJSON(),
            })) as AtomicPropertiesSchema;
    }
}
