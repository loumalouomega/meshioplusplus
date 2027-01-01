# COMSOL binary mesh (`.mphbin`)

The binary twin of the [COMSOL text mesh](./mphtxt.md): the same objects, element types, node order, entity indices and Selections, serialised in binary.

| | |
|---|---|
| **Format name** | `mphbin` |
| **Extensions** | `.mphbin` |
| **Read / Write** | ✓ / ✓ |
| **Extra dependencies** | — |

## Reading & writing

```python
import meshioplusplus

mesh = meshioplusplus.read("model.mphbin")
meshioplusplus.mphbin.write("out.mphbin", mesh)
```

To read a binary mesh from a ZIP archive, pass the file-like object returned by `ZipFile.open` to `meshioplusplus.mphbin.read`. The Python reader loads the member into memory. For Mesh versions before 4 it checks the record boundaries and entity indices in blocks. File paths still use the native reader when available.

## Encoding

- Integers are little-endian int32 and doubles little-endian float64.
- A string is an int32 length followed by one int32 code point per character.
- A file opens with the int32 values `0 1` (the version), then the tag count, which is how `sniff_format` recognises it.

Everything else — objects, Mesh versions, Selections, node order, what the writer derives — is described on the [mphtxt page](./mphtxt.md).

The binary layout follows COMSOL's [binary file format](https://doc.comsol.com/6.0/doc/com.comsol.help.comsol/comsol_api_fileformats.50.22.html) and [AWS Palace](https://github.com/awslabs/palace)'s reader. The committed fixture `tests/python/meshes/comsol/two_domains.mphbin` is written by `tools/gen_comsol_fixtures.py`, which encodes the same values as `two_domains.mphtxt` independently of meshio++.

## Verification against a COMSOL-written file

[Mendeley Data V1](https://doi.org/10.17632/kyf7zswhm3.1) publishes a COMSOL 5.3.0.316 `.mph` project whose root entry `mesh1.mphbin` is a native Mesh 2 binary record. Because it is an embedded project mesh rather than a standalone export, it checks the binary reader on COMSOL-written data without establishing the behavior of every standalone export. The archive is not redistributed here; to repeat the check locally:

1. Save the `.mph` file from the DOI as `sample.mph` in a working directory.
2. Extract the embedded mesh with `unzip -p sample.mph mesh1.mphbin > sample.mphbin`. The member is 25,352,200 bytes with SHA-256 `5339556e4be2e97a833072bc5827dadacef9dc06688f599eefdc5c152a8f3077`.
3. Read `sample.mphbin` with `meshioplusplus.read("sample.mphbin")`. Expect 484,808 2D points, 8 `vertex` elements, 104,060 `line` elements, and 865,552 `triangle` elements, with triangle `mphtxt:geom` entity IDs `1` (545,478 entries) and `3` (320,074 entries). The 104,060 lines match the set of edges belonging to exactly one triangle, and the C++ and Python readers agree on every coordinate, connectivity entry, and geometric entity ID.

To run the full parity and boundary-edge check automatically via pytest (passing either `sample.mphbin` or `sample.mph`):

```bash
MESHIOPLUSPLUS_COMSOL_MPHBIN=/path/to/sample.mphbin pytest tests/python/test_mphtxt.py -k test_external_comsol_mphbin
```

## Quirks & limitations

- **No provenance.** The format has no comment, so none is written. The writer still consults the provenance machinery, so `Mode.REQUIRED` raises there, as for the other formats without a slot.
- **32-bit values.** Values beyond 32 bits cannot be written.
