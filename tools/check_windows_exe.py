#!/usr/bin/env python3
"""check_windows_exe.py -- every DLL that coolsolve.exe needs must be part of Windows.

    python tools/check_windows_exe.py build/Release/coolsolve.exe

The Windows installer ships coolsolve.exe alone. A DLL that Windows does not have (the Visual C++ runtime, zlib) stops
the program at its start on a computer without it, and the machine that builds the program has it: only the list of
imports tells. Used by .github/workflows/packages.yml and build_installer.bat; it reads the file, so it runs anywhere.
Exit code: 0 when all the DLLs are part of Windows 10 and later, 1 otherwise.
"""

import re
import struct
import sys

# The api-ms-win-crt-* DLLs are the C runtime of Windows 10 and later.
PART_OF_WINDOWS = re.compile(
    r"^(api-ms-win-.*|ext-ms-win-.*|kernel32|kernelbase|ntdll|ucrtbase|ws2_32|mswsock|iphlpapi|advapi32|user32|gdi32"
    r"|shell32|shlwapi|ole32|oleaut32|bcrypt|crypt32|dbghelp|psapi|version|winmm)\.dll$", re.IGNORECASE)


def imported_dlls(data):
    """Names of the DLLs in the import table and the delay-load import table of a PE file."""
    pe = struct.unpack_from("<I", data, 0x3C)[0] if data[:2] == b"MZ" else len(data)
    if data[pe:pe + 4] != b"PE\0\0":
        raise ValueError("not a Windows program")
    n_sections, optional_size = struct.unpack_from("<H12xH", data, pe + 6)
    optional = pe + 24
    directories = optional + {0x20B: 112, 0x10B: 96}[struct.unpack_from("<H", data, optional)[0]]
    sections = [struct.unpack_from("<4I", data, optional + optional_size + 40 * i + 8) for i in range(n_sections)]

    def offset(rva):
        for size, address, raw_size, raw in sections:
            if address <= rva < address + max(size, raw_size):
                return raw + rva - address
        raise ValueError("address outside the sections: %#x" % rva)

    names = []
    for directory, entry_size, name_at in ((1, 20, 12), (13, 32, 4)):   # imports, delay-load imports
        rva = struct.unpack_from("<I", data, directories + 8 * directory)[0]
        if not rva:
            continue
        entry = offset(rva)
        while struct.unpack_from("<I", data, entry + name_at)[0]:
            start = offset(struct.unpack_from("<I", data, entry + name_at)[0])
            names.append(data[start:data.index(b"\0", start)].decode("ascii"))
            entry += entry_size
    return names


def main():
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    with open(sys.argv[1], "rb") as f:
        names = sorted(set(imported_dlls(f.read())), key=str.lower)
    missing = [n for n in names if not PART_OF_WINDOWS.match(n)]
    print("DLLs of %s: %s" % (sys.argv[1], ", ".join(names)))
    if not names:
        sys.exit("FAIL: no import found, the file was not read correctly")
    if missing:
        sys.exit("FAIL: not part of Windows, and not in the installer: " + ", ".join(missing))
    print("OK: all of them are part of Windows")


if __name__ == "__main__":
    main()
