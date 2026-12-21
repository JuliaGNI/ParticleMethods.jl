using ExplicitImports
using ParticleMethods

# Non-public HDF5 types and helpers imported explicitly in src/ParticleMethods.jl.
const NON_PUBLIC_IMPORTS = (
    :Dataset,         # HDF5
    :Group,           # HDF5
    :H5DataStore,     # HDF5
    :set_extent_dims # HDF5
)

# Non-public Base iterator and aliasing helpers accessed as Base.<name>.
const NON_PUBLIC_QUALIFIED = (
    :EltypeUnknown, # Base
    :unalias       # Base
)

test_explicit_imports(
    ParticleMethods;
    all_explicit_imports_are_public = (; ignore = NON_PUBLIC_IMPORTS),
    all_qualified_accesses_are_public = (; ignore = NON_PUBLIC_QUALIFIED)
)
