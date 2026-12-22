"""Regression tests for default in-memory HiFi bounds, 64-bit offsets, and comparator safety."""
from __future__ import annotations

import functools
import os
import random
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import pytest

from carina.assembler import find_or_build_core

INC_DIR = Path(__file__).resolve().parent.parent / "src" / "carina" / "cpp" / "include"


def _find_cxx() -> str:
    cxx = os.environ.get("CXX") or shutil.which("g++") or shutil.which("clang++")
    if not cxx:
        pytest.skip("C++20 compiler not available")
    return cxx


@functools.lru_cache(maxsize=1)
def _sanitizer_flags(cxx: str) -> tuple[str, ...]:
    with tempfile.TemporaryDirectory() as td:
        src, exe = Path(td) / "p.cpp", Path(td) / "p"
        src.write_text("int main(){return 0;}\n", encoding="utf-8")
        flags = ("-fsanitize=address,undefined", "-fno-omit-frame-pointer")
        res = subprocess.run([cxx, "-std=c++20", *flags, str(src), "-o", str(exe)], capture_output=True)
        if res.returncode == 0 and subprocess.run([str(exe)], capture_output=True).returncode == 0:
            return flags
    return ()


def _run_probe(tmp_path: Path, name: str, code: str, *, libstdcxx_debug: bool = False) -> subprocess.CompletedProcess[str]:
    cxx = _find_cxx()
    src, exe = tmp_path / f"{name}.cpp", tmp_path / name
    src.write_text(code, encoding="utf-8")
    cmd = [cxx, "-O1", "-g", "-std=c++20", f"-I{INC_DIR}", *_sanitizer_flags(cxx)]
    if libstdcxx_debug and sys.platform.startswith("linux") and "clang" not in Path(cxx).name:
        cmd.append("-D_GLIBCXX_DEBUG")
    prefix = Path(sys.prefix)
    if (prefix / "include" / "zlib.h").is_file():
        cmd += [f"-I{prefix / 'include'}", f"-L{prefix / 'lib'}", f"-Wl,-rpath,{prefix / 'lib'}"]
    subprocess.run(cmd + [str(src), "-o", str(exe), "-lz"], check=True, capture_output=True, text=True)
    return subprocess.run([str(exe)], capture_output=True, text=True, timeout=60)


def test_step7_denoised_verify_bounds_no_heap_oob(tmp_path: Path) -> None:
    """Step 7 denoised indel-resync walk must not read past DU/DV when indel jumps exceed 80 RLE bp."""
    code = r"""
#include <cassert>
#include <iomanip>
#include <iostream>
#include <random>
#include <string>
#include <vector>
#include "carina/carina_ec_poa.hpp"
#include "carina/carina_phased_graph.hpp"
int main() {
    static const char B[4] = {'A', 'C', 'G', 'T'};
    std::mt19937_64 rng(101);
    std::string base(10000, 'A');
    for (char& c : base) c = B[rng() & 3];
    auto mut = [](std::string& s, size_t p) {
        for (char c : B) if (c != s[p] && c != s[p - 1] && c != s[p + 1]) { s[p] = c; return; }
    };
    std::string c1 = base.substr(0, 1600), c2 = c1, c3 = c1;
    mut(c2, 200); for (int s = 0; s < 5; ++s) mut(c2, 30 + s * 30);
    mut(c3, 350); for (int s = 0; s < 5; ++s) mut(c3, 35 + s * 28);
    std::string h1 = c1, h2 = c2, h3 = c3;
    for (int b = 0; b < 12; ++b) {
        std::string ch = base.substr(1600 + b * 650, 650);
        if ((b & 1) == 0) {
            h1 += ch.substr(0, 300) + "ACGTACGTACGTACGTAC" + ch.substr(300); h2 += ch;
            h3 += ch.substr(0, 300) + "ACGTACGTACGTACGTAC" + ch.substr(300);
        } else {
            h1 += ch; h2 += ch.substr(0, 300) + "TGCATGCATGCATGCATG" + ch.substr(300); h3 += ch;
        }
    }
    h1 += base.substr(9400); h2 += base.substr(9400); h3 += base.substr(9400);
    std::vector<carina::Template> tmpls;
    const std::string* H[3] = {&h1, &h2, &h3};
    int id = 0;
    for (int h = 0; h < 3; ++h) {
        int n_r = (h == 2) ? 8 : 20;
        for (int r = 0; r < n_r; ++r) {
            size_t st = (r < 12) ? (size_t)(r * 2) : (size_t)(180 + (r - 12) * 2);
            std::string raw = H[h]->substr(st);
            bool stored_rc = (r & 1) != 0, phys_neg = ((r >> 1) & 1) != 0;
            std::string s = stored_rc ? carina::revcomp(raw) : raw;
            carina::Template tm;
            tm.id = id++; tm.seq = s; tm.rle = carina::rle_encode(s);
            tm.regime = 0; tm.err_rate = 0.002; tm.rle_err_rate = 0.001; tm.hp_sigma = 0.15;
            tm.flipped_canon = (phys_neg != stored_rc); tm.h = carina::hash_seq128(s);
            tmpls.push_back(std::move(tm));
        }
    }
    carina::RegimeMixture mix; mix.M = 1;
    mix.regimes.push_back({0, (int)tmpls.size(), 10000.0, 35.0, 0.002, 0.001, 0.15, 0.005, 0.005, false});
    auto [ovls, ph] = carina_v02::discover_contained_overlaps_and_phase(tmpls, mix, 1, 70);
    assert(!ovls.empty());
    std::cout << "OK " << ovls.size() << "\n";
    return 0;
}
"""
    res = _run_probe(tmp_path, "probe_step7", code)
    assert res.returncode == 0 and res.stdout.startswith("OK "), (res.returncode, res.stdout, res.stderr)


def test_build_hp_safe_windows_short_rle_long_raw_bounds(tmp_path: Path) -> None:
    """build_hp_safe_windows must clamp snap_safe bounds when Lrle <= 10 or window span < 20 RLE."""
    code = r"""
#include <cassert>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>
#include "carina/carina_ec_poa.hpp"
static void check_win(const std::string& raw) {
    auto rle = carina::rle_encode(raw);
    int32_t Lrle = (int32_t)rle.bases.size();
    std::vector<int32_t> off(Lrle + 1, 0);
    for (int32_t i = 0; i < Lrle; ++i) off[i + 1] = off[i] + rle.runs[i];
    auto wins = carina::ec_detail::build_hp_safe_windows(rle, off, 500, 350);
    assert(!wins.empty() && wins.front().first == 0 && wins.back().second == Lrle);
    for (size_t i = 0; i < wins.size(); ++i) {
        assert(0 <= wins[i].first && wins[i].first < wins[i].second && wins[i].second <= Lrle);
        if (i > 0) assert(wins[i].first > wins[i - 1].first);
    }
}
int main() {
    check_win(std::string(200,'A') + std::string(200,'C') + std::string(200,'G') + std::string(200,'T') + std::string(200,'A'));
    std::string s15; for (int i = 0; i < 15; ++i) s15.append(100, "ACGT"[i % 4]);
    check_win(s15);
    std::string tail = "ACGTACGTACGTACGTACGT"; for (int i = 0; i < 6; ++i) tail.append(250, "ACGT"[i % 4]);
    check_win(tail);
    std::cout << "OK\n";
    return 0;
}
"""
    res = _run_probe(tmp_path, "probe_hp_win", code, libstdcxx_debug=True)
    assert res.returncode == 0 and res.stdout.strip() == "OK", (res.returncode, res.stdout, res.stderr)


def test_poa_64bit_offsets_comparator_and_stitch_guard(tmp_path: Path) -> None:
    """Verify 64-bit POA/SeedSpan offsets, strict-weak-ordering sort, and stitch_rle_chain Lb < K2 guard."""
    code = r"""
#include <cassert>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>
#include "carina/carina_ec_poa.hpp"
#include "carina/string_graph.hpp"
int main() {
    static_assert(sizeof(carina::ec_detail::SeedSpan::beg) == 8 && sizeof(carina::ec_detail::SeedSpan::end) == 8);
    static_assert(sizeof(carina::ec_detail::PoaWorkspace::row_off[0]) == 8);
    std::vector<carina::RLESeq> rles = {carina::rle_encode("ACGTACGTACGTACGTACGT"), carina::rle_encode("ACGTA")};
    std::vector<carina::RLESeq> rc_rles = {carina::rle_revcomp(rles[0]), carina::rle_revcomp(rles[1])};
    std::vector<carina::Template> tmps(2);
    tmps[0].rle_err_rate = 0.001; tmps[1].rle_err_rate = 0.001;
    assert(!carina::stitch_rle_chain({0, 2}, {2}, rles, rc_rles, tmps, false, 0).empty());
    std::vector<carina::ec_detail::PoaInputSeq> seqs;
    std::string base(60, 'A');
    for (int i = 0; i < 60; ++i) seqs.push_back({base + std::string((i % 3) * 2, 'C'), 1, 1.0 + (i % 3) * 6e-10, (i % 2) == 1, 0});
    carina::ec_detail::PoaGraph poa; carina::ec_detail::PoaWorkspace ws; int64_t fc = 0, dc = 0;
    assert(!carina::ec_detail::run_window_poa(seqs, base, poa, ws, fc, dc).empty());
    std::cout << "OK\n";
    return 0;
}
"""
    res = _run_probe(tmp_path, "probe_poa_stitch", code, libstdcxx_debug=True)
    assert res.returncode == 0 and res.stdout.strip() == "OK", (res.returncode, res.stdout, res.stderr)


def test_cli_inmem_hifi_with_homopolymer_tail_read(tmp_path: Path) -> None:
    """Default in-memory HiFi CLI must assemble cleanly when input includes a long homopolymer read."""
    rng = random.Random(42)
    ref = "".join(rng.choice("ACGT") for _ in range(10_000))
    reads, out = tmp_path / "hifi_hp.fa", tmp_path / "asm.fa"
    with reads.open("w", encoding="utf-8") as f:
        for i in range(45):
            rlen = rng.randint(4000, 5500)
            st = rng.randint(0, len(ref) - rlen)
            f.write(f">r{i}\n{ref[st : st + rlen]}\n")
        f.write(">hp_tail\n" + ("A" * 200 + "C" * 200 + "G" * 200 + "T" * 200 + "A" * 200) + "\n")
    res = subprocess.run([str(find_or_build_core()), "--reads", str(reads), "--out", str(out), "--threads", "1"],
                         capture_output=True, text=True, timeout=60)
    assert res.returncode == 0 and out.is_file() and out.stat().st_size > 0, (res.returncode, res.stderr)
