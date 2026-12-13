
_create_group(h5::H5DataStore, name) = haskey(h5, name) ? h5[name] : create_group(h5, name)
