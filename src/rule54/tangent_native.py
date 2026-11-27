"""Optional GMP accelerator for the exact integer grid contractions."""

from array import array
import ctypes
from functools import lru_cache
from pathlib import Path
import struct
import subprocess
from .tangent_plan import plan


def compile_checker(directory):
    """Compile the packaged arithmetic loop inside a caller-owned temporary directory."""
    library = Path(directory) / "sutherland.so"
    command = [
        "c++",
        "-O3",
        "-std=c++17",
        "-shared",
        "-fPIC",
        str(Path(__file__).with_name("tangent_gmp.cpp")),
        "-o",
        str(library),
        "-lgmpxx",
        "-lgmp",
    ]
    try:
        subprocess.run(
            command, check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE
        )
    except (OSError, subprocess.CalledProcessError):
        return None
    return str(library)


@lru_cache(maxsize=1)
def _instance(library):
    (ls, hs, xs), tables, eq = plan()
    encoding = array("i", [len(ls), len(hs), len(xs), ls.index((63, 63))])
    if encoding.itemsize != 4:
        raise ValueError("The native schedule requires 32-bit C integers")
    for table in tables:
        encoding.append(len(table))
        for formula in table:
            encoding.append(len(formula))
            for term in formula:
                encoding.extend((*term, 1) if len(term) == 2 else term)
    encoding.append(len(eq))
    for pair in eq:
        encoding.extend(pair)
    lib = ctypes.CDLL(library)
    lib.make_schedule.argtypes = [ctypes.POINTER(ctypes.c_int)]
    lib.make_schedule.restype = ctypes.c_void_p
    lib.run_schedule.argtypes = [ctypes.c_void_p, ctypes.c_char_p, ctypes.c_size_t]
    lib.run_schedule.restype = ctypes.c_int
    lib.run_quadratic_schedule.argtypes = lib.run_schedule.argtypes
    lib.run_quadratic_schedule.restype = ctypes.c_int
    lib.free_schedule.argtypes = [ctypes.c_void_p]
    lib.free_schedule.restype = None
    pointer = lib.make_schedule((ctypes.c_int * len(encoding)).from_buffer(encoding))
    import weakref

    weakref.finalize(lib, lib.free_schedule, pointer)
    return lib, pointer, ls, hs


def verify_node(library, lax, h, hden, coordinates, lam):
    """Verify a complete integer local residual using signed, length-prefixed limbs."""
    lib, pointer, ls, hs = _instance(library)
    if len(coordinates) != 3422:
        raise ValueError("Incorrect derivative support size")
    values = (
        [lax.get(i, 0) for i in ls]
        + [h.get(i, 0) for i in hs]
        + coordinates
        + [hden, lam]
    )
    return _run(lib.run_schedule, pointer, values)


def _run(function, pointer, values):
    parts = []
    for v in values:
        n = int(v)
        size = (abs(n).bit_length() + 7) // 8
        parts.append(struct.pack("=i", -size if n < 0 else size))
        parts.append(abs(n).to_bytes(size, byteorder="little"))
    data = b"".join(parts)
    result = function(pointer, data, len(data))
    if result < 0:
        raise ValueError("Invalid integer stream")
    return result == 1


def verify_quadratic(library, lax, h, hden, coordinates, lam, radicand):
    """Verify every coefficient in the free rank-two quadratic integer algebra."""
    lib, pointer, ls, hs = _instance(library)
    if len(coordinates) != 3422:
        raise ValueError("Incorrect derivative support size")
    weights = [lax.get(i, (0, 0)) for i in ls]
    values = (
        [a for a, b in weights]
        + [b for a, b in weights]
        + [h.get(i, 0) for i in hs]
        + [a for a, b in coordinates]
        + [b for a, b in coordinates]
        + [hden, lam, radicand]
    )
    return _run(lib.run_quadratic_schedule, pointer, values)
