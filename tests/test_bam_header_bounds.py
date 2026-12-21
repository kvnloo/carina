"""Regression tests for corrupt BAM header integer-overflow, OOM, and record-geometry bounds."""
from __future__ import annotations

import resource
import struct
import subprocess
import zlib
from pathlib import Path

import pytest

from carina.assembler import find_or_build_core


def _bgzf_block(payload: bytes) -> bytes:
    co = zlib.compressobj(6, zlib.DEFLATED, -15)
    cdata = co.compress(payload) + co.flush()
    bsize = len(cdata) + 26 - 1
    hdr = b"\x1f\x8b\x08\x04" + b"\x00" * 6 + struct.pack("<H", 6) + b"BC" + struct.pack("<HH", 2, bsize)
    ftr = struct.pack("<II", zlib.crc32(payload) & 0xFFFFFFFF, len(payload) & 0xFFFFFFFF)
    return hdr + cdata + ftr


def _write_bgzf(path: Path, raw: bytes) -> Path:
    chunks = [raw[i : i + 65000] for i in range(0, len(raw), 65000)] or [b""]
    path.write_bytes(b"".join(_bgzf_block(c) for c in chunks) + _bgzf_block(b""))
    return path


def _make_valid_bam_rec(seq: str, name: bytes = b"r1") -> bytes:
    l_seq = len(seq)
    lut = {"A": 1, "C": 2, "G": 4, "T": 8}
    enc = bytearray((l_seq + 1) // 2)
    for i, ch in enumerate(seq):
        nib = lut.get(ch, 15)
        if i % 2 == 0:
            enc[i // 2] |= nib << 4
        else:
            enc[i // 2] |= nib
    rname = name + b"\x00"
    qual = bytes([30] * l_seq)
    body = struct.pack("<iiBBBBHHiiii", -1, -1, len(rname), 0, 0, 0, 0, 0x4, l_seq, -1, -1, 0)
    rec = body + rname + bytes(enc) + qual
    return struct.pack("<I", len(rec)) + rec


def _limit_as() -> None:
    # 512 MiB virtual cap is generous for tiny synthetic BAMs while catching 4 GiB bad_alloc.
    lim = 512 * 1024 * 1024
    resource.setrlimit(resource.RLIMIT_AS, (lim, lim))


def test_bam_u32_l_name_wraparound_fails_cleanly_without_4gb_alloc(tmp_path: Path) -> None:
    core = str(find_or_build_core())
    # l_name = 0xFFFFFFFD wraps (uint32_t)(l_name + 4) to 1 in peek_bam_zlib, then allocates ~4 GiB in read_bam_zlib.
    raw = b"BAM\x01" + struct.pack("<IiI", 0, 1, 0xFFFFFFFD) + b"X"
    bam = _write_bgzf(tmp_path / "wrap.bam", raw)
    proc = subprocess.run(
        [core, "--reads", str(bam), "--out", str(tmp_path / "out.fa"), "--threads", "1"],
        capture_output=True, text=True, timeout=15, preexec_fn=_limit_as,
    )
    assert proc.returncode > 0, f"expected clean non-zero error exit, got {proc.returncode}: {proc.stderr}"


def test_bam_corrupt_record_after_long_read_fails_closed(tmp_path: Path) -> None:
    core = str(find_or_build_core())
    # First read >= 2 kb triggers early exit in peek_bam_zlib; second record has truncated l_seq > block_size.
    long_seq = ("ACGTACGTGCATGCTAGCTAGCATGC" * 90)[:2200]
    rec1 = _make_valid_bam_rec(long_seq, b"long1")
    bad_body = struct.pack("<iiBBBBHHiiii", -1, -1, 2, 0, 0, 0, 0, 0x4, 1000, -1, -1, 0) + b"b\x00" + b"\x00\x00"
    rec2 = struct.pack("<I", len(bad_body)) + bad_body
    raw = b"BAM\x01" + struct.pack("<Ii", 0, 0) + rec1 + rec2
    bam = _write_bgzf(tmp_path / "bad_rec2.bam", raw)
    proc = subprocess.run(
        [core, "--reads", str(bam), "--out", str(tmp_path / "out.fa"), "--threads", "1"],
        capture_output=True, text=True, timeout=15,
    )
    assert proc.returncode > 0, f"corrupt second BAM record must fail closed, got rc={proc.returncode}"


def test_bam_4gb_l_text_header_fails_cleanly_without_oom(tmp_path: Path) -> None:
    core = str(find_or_build_core())
    # l_text = 0xFFFFFFF0 (~4 GiB) must stream-skip and hit EOF cleanly without bad_alloc/SIGABRT.
    raw = b"BAM" + struct.pack("<I", 0xFFFFFFF0) + b"header"
    bam = _write_bgzf(tmp_path / "huge_l_text.bam", raw)
    proc = subprocess.run(
        [core, "--reads", str(bam), "--out", str(tmp_path / "out.fa"), "--threads", "1"],
        capture_output=True, text=True, timeout=15, preexec_fn=_limit_as,
    )
    assert proc.returncode > 0, f"expected clean non-zero error exit, got {proc.returncode}: {proc.stderr}"
    assert "bad_alloc" not in proc.stderr, f"unexpected OOM allocation on huge l_text header: {proc.stderr}"


def test_bam_negative_n_ref_fails_cleanly(tmp_path: Path) -> None:
    core = str(find_or_build_core())
    raw = b"BAM" + struct.pack("<Ii", 0, -5)
    bam = _write_bgzf(tmp_path / "neg_nref.bam", raw)
    proc = subprocess.run(
        [core, "--reads", str(bam), "--out", str(tmp_path / "out.fa"), "--threads", "1"],
        capture_output=True, text=True, timeout=15, preexec_fn=_limit_as,
    )
    assert proc.returncode > 0, f"expected clean non-zero error exit, got {proc.returncode}: {proc.stderr}"
