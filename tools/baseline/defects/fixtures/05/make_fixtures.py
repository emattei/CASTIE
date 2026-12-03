#!/usr/bin/env python3
"""make_fixtures.py: write ticket 05's malformed PLINK and BGEN fixtures next to this script, from the tutorial
genotypes in baseline/tut/data. Each BGEN fixture gets a .sample and a .bgi copied from the tutorial, with the
.bgi offsets and sizes rewritten when a record changes length (a truncated file keeps the original index).
Run: python3 make_fixtures.py   (overwrites the fixtures)"""
import os, shutil, sqlite3, struct, zlib

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "..", "..", "..", "tut", "data")


def src(name): return os.path.join(DATA, name)
def u16(b, p): return struct.unpack_from("<H", b, p)[0]
def u32(b, p): return struct.unpack_from("<I", b, p)[0]


def write(name, data):
    with open(os.path.join(HERE, name), "wb") as f:
        f.write(data)


def copy(name, to): shutil.copyfile(src(name), os.path.join(HERE, to))


# ---- PLINK ----
bed = open(src("genotypes.bed"), "rb").read()
for case in ("plink_trunc", "plink_short_bed", "plink_short_bim", "plink_bim_4col", "plink_fam_1col", "plink_fam_blank"):
    for ext in ("bed", "bim", "fam"):
        copy("genotypes." + ext, case + "." + ext)
write("plink_trunc.bed", bed[: len(bed) // 2])          # cut mid-way: the second half of the markers is missing
write("plink_short_bed.bed", bed[:2])                   # no third magic byte


def cut_first_line(name, ncol):
    lines = open(src(name), "rb").read().split(b"\n")
    lines[0] = b"\t".join(lines[0].split()[:ncol])
    return b"\n".join(lines)


write("plink_short_bim.bim", cut_first_line("genotypes.bim", 3))  # first line keeps 3 of its 6 columns
write("plink_bim_4col.bim", cut_first_line("genotypes.bim", 4))
write("plink_fam_1col.fam", cut_first_line("genotypes.fam", 1))
write("plink_fam_blank.fam", open(src("genotypes.fam"), "rb").read() + b"\n")  # a trailing blank line

# ---- BGEN ----
raw = open(src("genotypes.bgen"), "rb").read()
start = u32(raw, 0) + 4                                 # first record
header, body = raw[:start], raw[start:]


def records(body):
    """Split layout-2 zlib records into [id block, K, alleles, compressed data, uncompressed length]."""
    out, p = [], 0
    while p < len(body):
        q = p
        for _ in range(3):
            q += 2 + u16(body, q)                       # varid, rsid, chrom
        q += 4                                          # position
        K = u16(body, q); idb = body[p:q]; q += 2
        alleles = []
        for _ in range(K):
            L = u32(body, q); alleles.append(body[q + 4:q + 4 + L]); q += 4 + L
        C, D = u32(body, q), u32(body, q + 4)
        out.append([idb, K, alleles, body[q + 8:q + 4 + C], D]); p = q + 4 + C
    return out


def pack(rec, compressed=True):
    idb, K, alleles, z, D = rec
    b = idb + struct.pack("<H", K) + b"".join(struct.pack("<I", len(a)) + a for a in alleles)
    if compressed:
        return b + struct.pack("<II", len(z) + 4, D) + z
    data = zlib.decompress(z)
    return b + struct.pack("<I", len(data)) + data      # layout 2, compression 0: C, then the data, no D


def bgi(name, sizes=None, nalleles=None):
    path = os.path.join(HERE, name + ".bgen.bgi")
    shutil.copyfile(src("genotypes.bgen.bgi"), path)
    copy("genotypes.sample", name + ".sample")
    if sizes is None:
        return
    db = sqlite3.connect(path)
    rows = db.execute("select file_start_position from Variant order by file_start_position").fetchall()
    pos = start
    for (old,), size in zip(rows, sizes):               # negative first, so no new offset collides with an old one
        db.execute("update Variant set file_start_position = ?, size_in_bytes = ? where file_start_position = ?",
                   (-pos, size, old))
        pos += size
    db.execute("update Variant set file_start_position = -file_start_position")
    if nalleles:
        db.execute("update Variant set number_of_alleles = ? where file_start_position = ?", (nalleles, start))
    db.commit(); db.close()


def write_bgen(name, header, recs, compressed=True, nalleles=None):
    parts = [pack(r, compressed) for r in recs]
    write(name + ".bgen", header + b"".join(parts))
    bgi(name, [len(p) for p in parts], nalleles)


def set_flags(h, compression=None, layout=None):
    p = 4 + u32(h, 4) - 4                               # flags: the last 4 bytes of the header block
    flags = u32(h, p)
    if compression is not None: flags = (flags & ~3) | compression
    if layout is not None: flags = (flags & ~(0xF << 2)) | (layout << 2)
    return h[:p] + struct.pack("<I", flags) + h[p + 4:]


recs = records(body)
N = u32(raw, 12)
assert len(recs) == 200 and all(r[1] == 2 and r[4] == 10 + 3 * N for r in recs)  # 8-bit unphased diploid bi-allelic
write_bgen("check", header, recs)
assert open(os.path.join(HERE, "check.bgen"), "rb").read() == raw  # the round trip is byte-exact
for ext in (".bgen", ".bgen.bgi", ".sample"):
    os.remove(os.path.join(HERE, "check" + ext))

# truncated mid-file; its index still lists all 200 records
write("bgen_trunc.bgen", raw[: start + len(body) // 2]); bgi("bgen_trunc")
# truncated exactly after record 100; its index still lists all 200 records
write("bgen_trunc_boundary.bgen", header + b"".join(pack(r) for r in recs[:100])); bgi("bgen_trunc_boundary")
# header cut after the sample count
write("bgen_short_header.bgen", raw[:16]); bgi("bgen_short_header")
# header says layout 1 (BGEN v1.1), which the reader does not decode; records unchanged
write("bgen_layout1.bgen", set_flags(header, layout=1) + body); bgi("bgen_layout1")
# a valid v1.2 file with uncompressed records (compression 0)
write_bgen("bgen_uncompressed", set_flags(header, compression=0), recs, compressed=False)
# first record's compressed length C = 3 (less than its own D field)
p = start + len(pack(recs[0])) - len(recs[0][3]) - 8
write("bgen_bad_C.bgen", raw[:p] + struct.pack("<I", 3) + raw[p + 4:]); bgi("bgen_bad_C")
# first record's uncompressed length D = 0xFFFFFFF0
write("bgen_bad_D.bgen", raw[:p + 4] + struct.pack("<I", 0xFFFFFFF0) + raw[p + 8:]); bgi("bgen_bad_D")
# second record's probability data cut to its first 10 + N bytes (no probabilities), with C and D to match
r2 = recs[1]; short = zlib.decompress(r2[3])[:10 + N]
write_bgen("bgen_short_D", header, [recs[0], [r2[0], 2, r2[2], zlib.compress(short), len(short)]] + recs[2:])
# first record's first allele length LA = 0x80000000
q = start + len(recs[0][0]) + 2
write("bgen_long_allele.bgen", raw[:q] + struct.pack("<I", 0x80000000) + raw[q + 4:]); bgi("bgen_long_allele")
# first record tri-allelic: K = 3 in the record and in its probability data, third allele "T"
r = recs[0]; data = bytearray(zlib.decompress(r[3])); data[4:6] = struct.pack("<H", 3)
write_bgen("bgen_multiallelic", header, [[r[0], 3, r[2] + [b"T"], zlib.compress(bytes(data)), len(data)]] + recs[1:],
           nalleles=3)
# first record haploid: minimum and maximum ploidy 1 (per-sample bytes left as they were)
data = bytearray(zlib.decompress(r[3])); data[6] = data[7] = 1
write_bgen("bgen_haploid", header, [[r[0], 2, r[2], zlib.compress(bytes(data)), len(data)]] + recs[1:])
# .sample file with one sample fewer than the BGEN header's sample count
write("bgen_sample_mismatch.bgen", raw); bgi("bgen_sample_mismatch")
s = open(src("genotypes.sample"), "rb").read().rstrip(b"\n").split(b"\n")
write("bgen_sample_mismatch.sample", b"\n".join(s[:-1]) + b"\n")
print("fixtures written to", HERE)
