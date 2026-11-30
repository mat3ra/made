from mat3ra.code.array_with_ids import ArrayWithIds
from mat3ra.esse.models.properties_directory.structural.basis.atomic_property import AtomicPropertySchema


class AtomicProperty(AtomicPropertySchema):
    values: ArrayWithIds
