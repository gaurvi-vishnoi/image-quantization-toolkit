import os
import struct

def read_ppm(path):
    with open(path, "rb") as f:
        if f.readline().strip() != b"P6":
            return None
        line = f.readline()
        while line.startswith(b"#"):
            line = f.readline()
        w, h = map(int, line.split())
        maxval = int(f.readline().strip())
        if maxval != 255:
            return None
        data = f.read(w*h*3)
        return w, h, data

def write_bmp(path, w, h, data):
    row_bytes = w * 3
    padding = (4 - (row_bytes % 4)) % 4
    filesize = 14 + 40 + (row_bytes + padding) * h

    with open(path, "wb") as f:
        f.write(b"BM")
        f.write(struct.pack("<I", filesize))
        f.write(struct.pack("<HH", 0, 0))
        f.write(struct.pack("<I", 54))

        f.write(struct.pack("<I", 40))
        f.write(struct.pack("<i", w))
        f.write(struct.pack("<i", h))
        f.write(struct.pack("<H", 1))
        f.write(struct.pack("<H", 24))
        f.write(struct.pack("<I", 0))
        f.write(struct.pack("<I", (row_bytes + padding) * h))
        f.write(struct.pack("<i", 2835))
        f.write(struct.pack("<i", 2835))
        f.write(struct.pack("<I", 0))
        f.write(struct.pack("<I", 0))

        for y in range(h-1, -1, -1):
            row_start = y * w * 3
            for x in range(w):
                r = data[row_start + x*3 + 0]
                g = data[row_start + x*3 + 1]
                b = data[row_start + x*3 + 2]
                f.write(bytes([b, g, r]))
            f.write(b"\x00" * padding)

print("Converting all .ppm files in this folder...\n")

for file in os.listdir():
    if file.lower().endswith(".ppm"):
        result = read_ppm(file)
        if result:
            w, h, data = result
            bmp_name = file.replace(".ppm", ".bmp")
            write_bmp(bmp_name, w, h, data)
            print("Converted:", file, "→", bmp_name)

print("\nDone.")
