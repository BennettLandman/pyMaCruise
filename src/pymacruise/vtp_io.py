"""Triangular VTK XML PolyData with zlib-compressed binary arrays."""

from __future__ import annotations

import base64
from pathlib import Path
import re
from tempfile import NamedTemporaryFile
import xml.etree.ElementTree as ET
import zlib

import numpy as np

from pymacruise.surfaces import SurfaceMesh, convert_surface_to_ras


_BLOCK_SIZE = 32768
# Standard VTK FieldData marking the physical coordinate convention.
_RAS_MM_FIELD = "pymacruise_ras_mm"
_DTYPES = {
    "Int8": "i1", "UInt8": "u1", "Int16": "i2", "UInt16": "u2",
    "Int32": "i4", "UInt32": "u4", "Int64": "i8", "UInt64": "u8",
    "Float32": "f4", "Float64": "f8",
}


def _write_array(
    parent: ET.Element, values: np.ndarray, vtk_type: str, *, name: str | None = None,
) -> None:
    array = ET.SubElement(parent, "DataArray", type=vtk_type, format="binary")
    if name is not None:
        array.set("Name", name)
    if values.ndim == 2:
        array.set("NumberOfComponents", str(values.shape[1]))

    data = memoryview(np.ascontiguousarray(values, dtype="<" + _DTYPES[vtk_type])).cast("B")
    blocks = [
        zlib.compress(data[start : start + _BLOCK_SIZE])
        for start in range(0, len(data), _BLOCK_SIZE)
    ]
    header = np.asarray(
        [len(blocks), _BLOCK_SIZE, len(data) % _BLOCK_SIZE, *(len(block) for block in blocks)],
        dtype="<u4",
    )
    # VTK encodes the compression header and compressed blocks separately.
    array.text = (base64.b64encode(header) + base64.b64encode(b"".join(blocks))).decode("ascii")


def write_vtp(mesh: SurfaceMesh, path: str | Path) -> Path:
    """Write zlib-compressed VTK XML PolyData with float64 geometry and data."""
    destination = Path(path)
    if destination.suffix.lower() != ".vtp":
        raise ValueError("VTK XML surface outputs must use the .vtp extension")
    root = ET.Element(
        "VTKFile", type="PolyData", version="0.1", byte_order="LittleEndian",
        header_type="UInt32", compressor="vtkZLibDataCompressor",
    )
    polydata = ET.SubElement(root, "PolyData")
    field_data = ET.SubElement(polydata, "FieldData")
    ET.SubElement(
        field_data, "DataArray", type="UInt8", Name=_RAS_MM_FIELD,
        NumberOfTuples="1", format="ascii",
    ).text = "1"
    piece = ET.SubElement(
        polydata, "Piece", NumberOfPoints=str(len(mesh.vertices)), NumberOfPolys=str(len(mesh.faces)),
        NumberOfVerts="0", NumberOfLines="0", NumberOfStrips="0",
    )
    point_data = ET.SubElement(piece, "PointData")
    for name, values in mesh.point_data.items():
        _write_array(point_data, values, "Float64", name=name)
    _write_array(ET.SubElement(piece, "Points"), mesh.vertices, "Float64")
    polys = ET.SubElement(piece, "Polys")
    index_type = "Int32" if max(len(mesh.vertices) - 1, mesh.faces.size) <= np.iinfo(np.int32).max else "Int64"
    _write_array(polys, mesh.faces.ravel(), index_type, name="connectivity")
    offsets = np.arange(3, mesh.faces.size + 1, 3, dtype=_DTYPES[index_type])
    _write_array(polys, offsets, index_type, name="offsets")

    destination.parent.mkdir(parents=True, exist_ok=True)
    temporary = NamedTemporaryFile(dir=destination.parent, delete=False)
    staged = Path(temporary.name)
    try:
        with temporary:
            ET.ElementTree(root).write(temporary, encoding="utf-8", xml_declaration=True)
        staged.replace(destination)
    finally:
        staged.unlink(missing_ok=True)
    return destination


def _read_xml(source: Path) -> tuple[ET.Element, dict[int, memoryview], bool]:
    data = source.read_bytes()
    # Raw appended data can contain bytes that an XML parser would reject.
    start = re.search(rb"<AppendedData\b[^>]*>\s*_", data)
    if start is None:
        return ET.fromstring(data), {}, False
    end = data.rfind(b"</AppendedData>")
    if end < start.end():
        raise ValueError("Missing end of VTK XML appended data")
    root = ET.fromstring(data[: start.end()] + data[end:])
    appended = root.find("AppendedData")
    if appended is None:
        raise ValueError("Missing VTK XML AppendedData element")
    encoding = appended.get("encoding", "base64")
    if encoding not in ("raw", "base64"):
        raise ValueError(f"Unsupported VTK XML appended encoding {encoding!r}")
    payload = memoryview(data)[start.end() : end]
    offsets = sorted({int(array.attrib["offset"]) for array in root.findall(".//*[@format='appended']")})
    if offsets and (offsets[0] < 0 or offsets[-1] >= len(payload)):
        raise ValueError("VTK XML appended array offset is outside the payload")
    limits = offsets[1:] + [len(payload)]
    return root, {offset: payload[offset:limit] for offset, limit in zip(offsets, limits)}, encoding == "base64"


def _decode_base64(data: bytes) -> bytes:
    encoded = b"".join(data.split())
    # VTK can put base64 padding between the header and payload.
    return b"".join(
        base64.b64decode(chunk, validate=True)
        for chunk in re.split(rb"(?<==)(?=[A-Za-z0-9+/])", encoded)
    )


def _binary_values(
    payload: bytes | memoryview, header_type: np.dtype, expected: int, compressed: bool,
) -> bytes | memoryview:
    word = header_type.itemsize
    if not compressed:
        if len(payload) < word + expected or np.frombuffer(payload, header_type, count=1)[0] != expected:
            raise ValueError("VTK XML binary length does not match the array size")
        return memoryview(payload)[word : word + expected]

    blocks, block_size, last_size = map(int, np.frombuffer(payload, header_type, count=3))
    if not blocks or not block_size or last_size > block_size:
        raise ValueError("Invalid VTK XML compression header")
    last_size = last_size or block_size
    cursor = (3 + blocks) * word
    if cursor > len(payload) or (blocks - 1) * block_size + last_size != expected:
        raise ValueError("VTK XML compressed length does not match the array size")
    sizes = np.frombuffer(payload, header_type, count=blocks, offset=3 * word)
    pieces = []
    for index, size in enumerate(sizes):
        end = cursor + int(size)
        block = last_size if index == blocks - 1 else block_size
        if end > len(payload):
            raise ValueError("Truncated VTK XML compressed block")
        decoder = zlib.decompressobj()
        value = decoder.decompress(memoryview(payload)[cursor:end], block + 1)
        if len(value) != block or not decoder.eof or decoder.unused_data:
            raise ValueError("Invalid VTK XML compressed block")
        pieces.append(value)
        cursor = end
    return b"".join(pieces)


def read_vtp(path: str | Path, *, input_frame: str | None = None) -> SurfaceMesh:
    """Read a triangular VTK XML PolyData file with RAS+ mm output coordinates."""
    source = Path(path)
    try:
        root, appended, appended_base64 = _read_xml(source)
        pieces = root.findall("./PolyData/Piece")
        if root.tag != "VTKFile" or root.get("type") != "PolyData" or len(pieces) != 1:
            raise ValueError("Expected a VTK XML PolyData file with one Piece")
        piece = pieces[0]
        if any(int(piece.get(key, "0")) for key in ("NumberOfVerts", "NumberOfLines", "NumberOfStrips")):
            raise ValueError("Only triangular VTK XML polygons are supported")
        n_points = int(piece.attrib["NumberOfPoints"])
        n_faces = int(piece.attrib["NumberOfPolys"])
        if n_points < 3 or n_faces < 1:
            raise ValueError("Expected at least three VTK XML points and one triangle")
        order = {"LittleEndian": "<", "BigEndian": ">"}[root.get("byte_order", "LittleEndian")]
        header_type = np.dtype(order + {"UInt32": "u4", "UInt64": "u8"}[root.get("header_type", "UInt32")])
        compressor = root.get("compressor")
        if compressor not in (None, "vtkZLibDataCompressor"):
            raise ValueError(f"Unsupported VTK XML compressor {compressor!r}")

        def read_array(array: ET.Element, tuples: int, components: int) -> np.ndarray:
            dtype = np.dtype(order + _DTYPES[array.attrib["type"]])
            if components < 1 or int(array.get("NumberOfComponents", "1")) != components:
                raise ValueError("Unexpected VTK XML array component count")
            count = tuples * components
            encoding = array.get("format", "ascii")
            if encoding == "ascii":
                values = np.asarray((array.text or "").split(), dtype=dtype)
                if values.size != count:
                    raise ValueError("VTK XML ASCII length does not match the array size")
                return values
            if encoding == "binary":
                payload = _decode_base64((array.text or "").encode("ascii"))
            elif encoding == "appended":
                payload = appended[int(array.attrib["offset"])]
                if appended_base64:
                    payload = _decode_base64(bytes(payload))
            else:
                raise ValueError(f"Unsupported VTK XML array encoding {encoding!r}")
            raw = _binary_values(payload, header_type, count * dtype.itemsize, compressor is not None)
            return np.frombuffer(raw, dtype)

        points = piece.findall("./Points/DataArray")
        connectivity = piece.find("./Polys/DataArray[@Name='connectivity']")
        offsets = piece.find("./Polys/DataArray[@Name='offsets']")
        if len(points) != 1 or connectivity is None or offsets is None:
            raise ValueError("Missing VTK XML points or polygon arrays")
        vertices = read_array(points[0], n_points, 3).reshape(-1, 3)
        ends = read_array(offsets, n_faces, 1)
        if ends.dtype.kind not in "iu" or not np.array_equal(ends, np.arange(3, 3 * n_faces + 1, 3)):
            raise ValueError("Only triangular VTK XML polygons are supported")
        faces = read_array(connectivity, 3 * n_faces, 1)
        if faces.dtype.kind not in "iu":
            raise ValueError("VTK XML polygon connectivity must contain integers")
        point_data = {}
        for array in piece.findall("./PointData/DataArray"):
            name = array.get("Name")
            if not name or name in point_data:
                raise ValueError("VTK XML vertex data must have unique, nonempty names")
            components = int(array.get("NumberOfComponents", "1"))
            values = read_array(array, n_points, components)
            point_data[name] = values if components == 1 else values.reshape(n_points, components)
        mesh = SurfaceMesh(vertices, faces.reshape(-1, 3), point_data=point_data)
    except (ET.ParseError, KeyError, ValueError, OverflowError, zlib.error) as exc:
        raise ValueError(f"Invalid VTK XML surface {source}: {exc}") from exc

    tagged = root.find(f"./PolyData/FieldData/DataArray[@Name='{_RAS_MM_FIELD}']") is not None
    frame = None if input_frame is None else input_frame.upper().replace("+", "")
    if tagged and frame not in (None, "RAS"):
        raise ValueError("Explicit surface frame conflicts with VTK XML frame metadata")
    if tagged:
        return mesh
    if frame is None:
        raise ValueError("Untagged VTK XML surface requires input_frame='RAS' or 'LPS'")
    return convert_surface_to_ras(mesh, input_frame=frame)
