import base64
import struct
import xml.etree.ElementTree as ET
import zlib

import numpy as np
import pytest

from pymacruise import SurfaceMesh, read_surface, write_surface


@pytest.mark.parametrize("n_points", [4096, 4097])
def test_compressed_vtp_preserves_multiblock_float64_data(tmp_path, n_points):
    # Exercise both an exact multiple of the compression block size and a partial final block.
    values = np.arange(n_points, dtype=np.float64)
    vertices = np.column_stack((values / 7, values / 11, values / 13))
    mesh = SurfaceMesh(
        vertices, np.array([[0, 1, 2]]),
        point_data={"thickness mm": vertices[:, 0], "vectors": vertices[:, 1:]},
    )
    path = write_surface(mesh, tmp_path / "nested" / "surface.vtp")
    root = ET.parse(path).getroot()
    assert root.get("compressor") == "vtkZLibDataCompressor"
    assert root.find(".//Points/DataArray").get("type") == "Float64"
    restored = read_surface(path)
    np.testing.assert_array_equal(restored.vertices, mesh.vertices)
    np.testing.assert_array_equal(restored.faces, mesh.faces)
    for name in mesh.point_data:
        np.testing.assert_array_equal(restored.point_data[name], mesh.point_data[name])
    with pytest.raises(ValueError, match="conflicts"):
        read_surface(path, input_frame="LPS")


@pytest.mark.parametrize("encoding", ["ascii", "binary", "base64", "raw"])
def test_read_external_vtp_encodings(tmp_path, encoding):
    root = ET.Element("VTKFile", type="PolyData", byte_order="BigEndian", header_type="UInt64")
    if encoding in ("binary", "base64"):
        root.set("compressor", "vtkZLibDataCompressor")
    piece = ET.SubElement(ET.SubElement(root, "PolyData"), "Piece", NumberOfPoints="3", NumberOfPolys="1")
    points = ET.SubElement(piece, "Points")
    polys = ET.SubElement(piece, "Polys")
    point_data = ET.SubElement(piece, "PointData")
    payload = bytearray()
    for parent, name, vtk_type, dtype, components, values in (
        (points, "Points", "Float32", ">f4", 3, [0, 0, 0, 1, 0, 0, 0, 1, 0]),
        (polys, "connectivity", "Int64", ">i8", 1, [0, 1, 2]),
        (polys, "offsets", "Int64", ">i8", 1, [3]),
        (point_data, "label", "UInt8", "u1", 1, [1, 2, 3]),
    ):
        array = ET.SubElement(parent, "DataArray", Name=name, type=vtk_type, NumberOfComponents=str(components))
        if encoding == "ascii":
            array.set("format", "ascii")
            array.text = " ".join(map(str, values))
            continue
        data = np.asarray(values, dtype=dtype).tobytes()
        if encoding == "raw":
            record = struct.pack(">Q", len(data)) + data
        else:
            block = zlib.compress(data)
            header = struct.pack(">4Q", 1, 32768, len(data), len(block))
            record = base64.b64encode(header) + base64.b64encode(block)
        if encoding == "binary":
            array.set("format", "binary")
            array.text = record.decode("ascii")
        else:
            array.set("format", "appended")
            array.set("offset", str(len(payload)))
            payload.extend(record)
    if payload:
        ET.SubElement(root, "AppendedData", encoding=encoding).text = "_PAYLOAD"

    path = tmp_path / "external.vtp"
    path.write_bytes(ET.tostring(root).replace(b"_PAYLOAD", b"_" + payload))
    with pytest.raises(ValueError, match="Untagged VTK XML"):
        read_surface(path)
    mesh = read_surface(path, input_frame="RAS")
    np.testing.assert_array_equal(mesh.vertices, [[0, 0, 0], [1, 0, 0], [0, 1, 0]])
    np.testing.assert_array_equal(mesh.faces, [[0, 1, 2]])
    np.testing.assert_array_equal(mesh.point_data["label"], [1, 2, 3])
    if encoding == "raw":
        with pytest.warns(UserWarning, match="LPS"):
            lps = read_surface(path, input_frame="LPS")
        np.testing.assert_array_equal(lps.vertices, mesh.vertices * [-1, -1, 1])

    if encoding == "ascii":
        polys.find("./DataArray[@Name='offsets']").text = "4"
        path.write_bytes(ET.tostring(root))
        with pytest.raises(ValueError, match="Only triangular"):
            read_surface(path, input_frame="RAS")
