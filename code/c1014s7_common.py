"""convert_20261014 slice 7 helpers (run inside Voyager Jobs). Builds on o5c_A1_common / b3w10_common / b3w3_common.
src_copy(): release files -> bids/sourcedata/<label>/ : MAT files get the text-header date day -> 01 (streamed copy), everything else is hard-linked
(cp -al semantics, falls back to copy). Writes DEIDENTIFICATION_MANIFEST.tsv. copy_code7(): converter + helpers into code/."""
import hashlib, os, shutil, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from b3w3_common import add_electrodes_na  # noqa: F401
from o5c_A1_common import (write_run, write_epochs, events_json, finalize_common, wtsv, wjson, mat_strings, flag_strings,  # noqa: F401
                           h5str, h5cellstr, scrub_mat_header, CH_COLS)

R = os.environ.get("R", "/voyager/ceph/groups/sdp190/bpinto/ieeg-nemar-20261005")
O5 = os.path.join(R, "work", "open500")


def _sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 24), b""):
            h.update(b)
    return h.hexdigest()


def src_copy(pairs, SD, hash_big=True):
    """pairs: [(src_path, rel_dst)]. Returns manifest rows."""
    rows = []
    for src, rel in pairs:
        dst = os.path.join(SD, rel)
        os.makedirs(os.path.dirname(dst), exist_ok=True)
        if os.path.exists(dst):
            os.remove(dst)
        size = os.path.getsize(src)
        with open(src, "rb") as f:
            head = f.read(128)
        if rel.lower().endswith((".mat", ".set")) and head[:6] == b"MATLAB":
            nh, ch = scrub_mat_header(head[:116] + b"\0" * 0)
            with open(src, "rb") as fi, open(dst, "wb") as fo:
                b = fi.read(116)
                fo.write(nh[:116] if ch else b)
                shutil.copyfileobj(fi, fo, 1 << 24)
            change = "MAT text header date -> Mmm 01 yyyy" if ch else "copied unchanged"
        else:
            try:
                os.link(src, dst); change = "hard link (unchanged)"
            except OSError:
                shutil.copy2(src, dst); change = "copied unchanged"
        so = _sha(src) if (hash_big or size < 2e9) else "n/a"
        sh = so if change.startswith(("hard", "copied")) else _sha(dst)
        rows.append([rel, size, so, sh, change])
    wtsv(os.path.join(SD, "DEIDENTIFICATION_MANIFEST.tsv"), ["path", "bytes_original", "sha256_original", "sha256_here", "change"], rows)
    return rows


def copy_code7(OUT, conv_file):
    os.makedirs(os.path.join(OUT, "code"), exist_ok=True)
    H = os.path.dirname(os.path.abspath(__file__))
    for fn in [conv_file, "c1014s7_common.py", "o5c_A1_common.py", "b3w10_common.py", "b3w3_common.py"]:
        shutil.copy(os.path.join(H, os.path.basename(fn)), os.path.join(OUT, "code", os.path.basename(fn)))


GEN = lambda name, desc: [{"Name": name, "Description": desc + " Code in code/."}]
