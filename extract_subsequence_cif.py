#!/usr/bin/env python3
"""
从 PDB mmCIF 中按目标序列提取指定链（或子序列）的坐标，并保存为新 CIF。
序列从表头 entity_poly_seq（及 _entity_poly_seq.hetero）读取完整序列，不做从坐标残基推断。
若目标序列与 CIF 序列一致则保留原有残基编号（如 9-82）；若不一致则做序列比对并 shift。
输出 CIF 中会保存完整序列信息（entity_poly / entity_poly_seq）。
若 target_chain 未指定（空字符串），则遍历所有链直到找到目标序列匹配的链为止。

批量模式（CSV）：
  python extract_subsequence_cif.py <csv_path> <input_cif_dir> <output_dir> [-j N]
  -j N：进程数，默认 1；N>1 时多进程并行。
  CSV 列：pdbid, chain_number, chain_id, scope_id, sequence（或有 Target 无 scope_id）
  输入 CIF：{input_cif_dir}/{pdbid}.cif
  输出命名：有 scope_id 列时 scope 非空 -> {pdbid}_{scope_id}.cif，否则 -> {pdbid}_{chain_id}.cif；
           无 scope_id 列时 -> {Target}.cif
"""

import csv
import re
import sys
from pathlib import Path
from urllib.request import urlopen, Request
from urllib.error import URLError, HTTPError

# 标准氨基酸三字母 -> 单字母
AA3_TO_1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
    "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
    "TYR": "Y", "VAL": "V",
    "SEC": "U", "PYL": "O", "UNK": "X",
    "MSE": "M", "HYP": "P", "PCA": "E", "ACE": "X", "FOR": "X",
}


def aa3_to_1(mon_id: str) -> str:
    """三字母残基转单字母，非标准或未知返回 X"""
    u = mon_id.strip().upper()
    return AA3_TO_1.get(u, "X")


def parse_cif_loops_and_keys(path: str):
    """解析 CIF：返回所有 loop_ 表（列名+行）和单键值对。"""
    with open(path, "r", encoding="utf-8", errors="replace") as f:
        content = f.read()

    lines = []
    for line in content.split("\n"):
        s = line.strip()
        if s.startswith("#"):
            continue
        lines.append(line)

    blocks = []
    current = None
    i = 0
    while i < len(lines):
        line = lines[i]
        stripped = line.strip()
        if not stripped:
            i += 1
            continue
        if stripped.startswith("data_"):
            if current:
                blocks.append(current)
            current = {"name": stripped[5:].strip(), "keys": {}, "loops": []}
            i += 1
            continue
        if current is None:
            i += 1
            continue
        if stripped.startswith("loop_"):
            i += 1
            col_names = []
            while i < len(lines) and lines[i].strip().startswith("_"):
                col_names.append(lines[i].strip().split()[0])
                i += 1
            rows = []
            while i < len(lines):
                s = lines[i].strip()
                if not s or s.startswith("_") or s == "loop_":
                    break
                row = _split_cif_value_line(lines[i])
                if len(row) >= len(col_names):
                    rows.append(row[: len(col_names)])
                i += 1
            if col_names:
                current["loops"].append((col_names, rows))
            continue
        if stripped.startswith("_"):
            parts = stripped.split(None, 1)
            key = parts[0]
            val = parts[1].strip() if len(parts) > 1 else ""
            if val.startswith("'"):
                val = val[1:].rstrip("'").replace("\\'", "'")
            elif val.startswith('"'):
                val = val[1:].rstrip('"').replace('\\"', '"')
            elif val == "?" or val == ".":
                val = "?"
            if key not in current["keys"]:
                current["keys"][key] = val
            i += 1
            continue
        i += 1
    if current:
        blocks.append(current)
    return blocks


def _split_cif_value_line(line: str):
    row = []
    line = line.strip()
    i = 0
    while i < len(line):
        while i < len(line) and line[i] in " \t":
            i += 1
        if i >= len(line):
            break
        if line[i] in "'\"":
            q = line[i]
            i += 1
            start = i
            while i < len(line):
                if line[i] == "\\" and i + 1 < len(line):
                    i += 2
                    continue
                if line[i] == q:
                    break
                i += 1
            row.append(line[start:i].replace("\\" + q, q))
            i += 1
            continue
        start = i
        while i < len(line) and line[i] not in " \t":
            i += 1
        row.append(line[start:i])
    return row


def get_loop_table(blocks, loop_start_key: str):
    for blk in blocks:
        for cols, rows in blk["loops"]:
            if cols and cols[0].startswith(loop_start_key):
                return cols, rows
    return None


def get_key(blocks, key: str, default=None):
    for blk in blocks:
        if key in blk["keys"]:
            return blk["keys"][key]
    return default


def get_entity_id_for_chain(blocks, target_chain: str):
    ep = get_loop_table(blocks, "_entity_poly.entity_id")
    if ep:
        cols, rows = ep
        try:
            eid_idx = cols.index("_entity_poly.entity_id")
            strand_key = "_entity_poly.pdbx_strand_id"
            if strand_key in cols:
                strand_idx = cols.index(strand_key)
                for row in rows:
                    if len(row) > max(eid_idx, strand_idx):
                        eid = row[eid_idx].strip()
                        strands = row[strand_idx].strip()
                        if target_chain in (s.strip() for s in re.split(r"[\s,;]+", strands) if s.strip()):
                            return eid
        except ValueError:
            pass
    # 单链 CIF：entity_poly 常为 key-value 而非 loop
    strand_kv = get_key(blocks, "_entity_poly.pdbx_strand_id")
    if strand_kv and strand_kv.strip() == target_chain:
        eid = get_key(blocks, "_entity_poly.entity_id")
        if eid:
            return eid.strip()
    asite = get_atom_site_parsed(blocks)
    if asite:
        _, site_rows = asite
        auth_key = "_atom_site.auth_asym_id"
        label_key = "_atom_site.label_asym_id"
        for r in site_rows:
            if r.get(auth_key, "").strip() == target_chain:
                label_asym = r.get(label_key, "").strip()
                if label_asym:
                    eid = get_entity_id_from_struct_asym(blocks, label_asym)
                    if eid:
                        return eid
    # 回退：将 chain_id 当作 label_asym_id 查 struct_asym（部分 CIF 中 auth 与 label 不一致）
    eid = get_entity_id_from_struct_asym(blocks, target_chain)
    if eid:
        return eid
    return None


def get_entity_id_from_struct_asym(blocks, label_asym_id: str):
    sa = get_loop_table(blocks, "_struct_asym.id")
    if sa:
        cols, rows = sa
        try:
            id_idx = cols.index("_struct_asym.id")
            eid_idx = cols.index("_struct_asym.entity_id")
        except ValueError:
            pass
        else:
            for row in rows:
                if len(row) > max(id_idx, eid_idx) and row[id_idx].strip() == label_asym_id:
                    return row[eid_idx].strip()
    # 单链 CIF：struct_asym 常为 key-value 而非 loop
    id_kv = get_key(blocks, "_struct_asym.id")
    if id_kv and id_kv.strip() == label_asym_id:
        eid = get_key(blocks, "_struct_asym.entity_id")
        if eid:
            return eid.strip()
    return None


def get_label_asym_for_entity(blocks, entity_id: str):
    sa = get_loop_table(blocks, "_struct_asym.id")
    if sa:
        cols, rows = sa
        try:
            id_idx = cols.index("_struct_asym.id")
            eid_idx = cols.index("_struct_asym.entity_id")
        except ValueError:
            pass
        else:
            for row in rows:
                if len(row) > max(id_idx, eid_idx) and row[eid_idx].strip() == entity_id:
                    return row[id_idx].strip()
    # 单链 CIF：struct_asym 为 key-value
    eid_kv = get_key(blocks, "_struct_asym.entity_id")
    if eid_kv and eid_kv.strip() == entity_id:
        id_kv = get_key(blocks, "_struct_asym.id")
        if id_kv:
            return id_kv.strip()
    return None


def get_all_struct_asym_list(blocks):
    """返回所有 (label_asym_id, entity_id) 列表，用于未指定链时遍历。"""
    sa = get_loop_table(blocks, "_struct_asym.id")
    if sa:
        cols, rows = sa
        try:
            id_idx = cols.index("_struct_asym.id")
            eid_idx = cols.index("_struct_asym.entity_id")
        except ValueError:
            pass
        else:
            if rows:
                return [(row[id_idx].strip(), row[eid_idx].strip()) for row in rows if len(row) > max(id_idx, eid_idx)]
    # 单链 CIF：struct_asym 为 key-value
    id_kv = get_key(blocks, "_struct_asym.id")
    eid_kv = get_key(blocks, "_struct_asym.entity_id")
    if id_kv and eid_kv:
        return [(id_kv.strip(), eid_kv.strip())]
    return []


def fetch_pdb_fasta(pdbid: str, timeout: int = 15) -> dict:
    """
    从 RCSB 下载 PDB 条目的 FASTA，返回 {chain_id: sequence}。
    链名从 FASTA 头解析，如 ">4DZG:A|..." -> "A"。
    """
    pdbid = pdbid.upper().strip()[:4]
    url = f"https://www.rcsb.org/fasta/entry/{pdbid}"
    out = {}
    try:
        req = Request(url, headers={"User-Agent": "Mozilla/5.0 (compatible; CIF-extract/1.0)"})
        with urlopen(req, timeout=timeout) as resp:
            raw = resp.read().decode("utf-8", errors="replace")
    except (URLError, HTTPError, OSError) as e:
        return out
    seq_lines = []
    current_chain = None
    for line in raw.splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if current_chain is not None and seq_lines:
                out[current_chain] = "".join(seq_lines).replace(" ", "").upper()
            seq_lines = []
            segments = line[1:].split("|")
            first = segments[0].strip() if segments else ""
            second = segments[1].strip() if len(segments) > 1 else ""
            if ":" in first:
                current_chain = first.split(":")[-1].strip()
                if current_chain.upper().startswith("CHAIN"):
                    current_chain = current_chain[5:].strip()
            else:
                # 从第二段解析 "Chain A" 或 "Chains A, B, C"，取第一个链字母，避免用 pdbid 当 chain_id
                m = re.search(r"Chain(?:s)?\s+([A-Za-z])", second, re.IGNORECASE)
                if m:
                    current_chain = m.group(1).upper()
                else:
                    current_chain = first[:4] if len(first) >= 4 else first
        else:
            seq_lines.append(line)
    if current_chain is not None and seq_lines:
        out[current_chain] = "".join(seq_lines).replace(" ", "").upper()
    return out


def build_full_sequence_from_entity_poly_seq(blocks, entity_id: str):
    eps = get_loop_table(blocks, "_entity_poly_seq.entity_id")
    if not eps:
        return "", []
    cols, rows = eps
    try:
        eid_idx = cols.index("_entity_poly_seq.entity_id")
        num_idx = cols.index("_entity_poly_seq.num")
        mon_idx = cols.index("_entity_poly_seq.mon_id")
        hetero_idx = cols.index("_entity_poly_seq.hetero")
    except ValueError:
        return "", []
    seq_list = []
    for row in rows:
        if len(row) <= max(eid_idx, num_idx, mon_idx, hetero_idx) or row[eid_idx].strip() != entity_id:
            continue
        try:
            num = int(row[num_idx].strip())
        except ValueError:
            continue
        mon_id = row[mon_idx].strip()
        hetero = row[hetero_idx].strip().lower() if hetero_idx < len(row) else "n"
        seq_list.append((num, mon_id, hetero))
    seq_list.sort(key=lambda x: x[0])
    one_letter = "".join(aa3_to_1(m) for _, m, _ in seq_list)
    return one_letter, seq_list


def _best_overlap_identity(full: str, target: str, start_0based: int) -> float:
    """full[start:start+len(target)] 与 target 的相同字符比例（X 与任意匹配）。"""
    n = len(target)
    if start_0based + n > len(full) or start_0based < 0:
        return 0.0
    match = sum(1 for i in range(n) if target[i] == full[start_0based + i] or target[i] == "X" or full[start_0based + i] == "X")
    return match / n if n else 0.0


def find_target_in_full(target_sequence: str, full_sequence: str, min_similarity: float = 0.90):
    """在完整序列中定位目标。先精确/子串/shift，失败则用相似度滑动窗口。"""
    t = target_sequence.upper().replace(" ", "")
    f = full_sequence.upper().replace(" ", "")
    if t == f:
        return 1, len(f)
    idx = f.find(t)
    if idx != -1:
        return idx + 1, idx + len(t)
    for shift in range(-len(f) + 1, len(f)):
        match_len = 0
        for i in range(len(t)):
            j = i + shift
            if 0 <= j < len(f) and t[i] == f[j]:
                match_len += 1
            else:
                match_len = 0
        if match_len == len(t):
            start = 1 + shift
            end = shift + len(t)
            if start >= 1 and end <= len(f):
                return start, end
    if len(t) <= len(f) and len(t) > 0:
        best_identity, best_start = 0.0, -1
        for start in range(0, len(f) - len(t) + 1):
            ident = _best_overlap_identity(f, t, start)
            if ident >= min_similarity and ident > best_identity:
                best_identity, best_start = ident, start
        if best_start >= 0:
            return best_start + 1, best_start + len(t)
    return None


AA1_TO_3 = {
    "A": "ALA", "R": "ARG", "N": "ASN", "D": "ASP", "C": "CYS", "Q": "GLN",
    "E": "GLU", "G": "GLY", "H": "HIS", "I": "ILE", "L": "LEU", "K": "LYS",
    "M": "MET", "F": "PHE", "P": "PRO", "S": "SER", "T": "THR", "W": "TRP",
    "Y": "TYR", "V": "VAL", "U": "SEC", "O": "PYL", "X": "UNK",
}


def sequence_to_entity_poly_seq_rows_no_bio(one_letter_seq: str, entity_id: str = "1"):
    rows = []
    for i, a in enumerate(one_letter_seq, start=1):
        mon_id = AA1_TO_3.get(a.upper(), "UNK")
        rows.append((i, mon_id, "n"))
    return rows


def get_atom_site_parsed(blocks):
    asite = get_loop_table(blocks, "_atom_site.group_PDB")
    if not asite:
        return None
    cols, rows = asite
    out = []
    for row in rows:
        d = {c: row[i] if i < len(row) else "?" for i, c in enumerate(cols)}
        out.append(d)
    return cols, out


def extract_subsequence_cif(
    input_cif_file: str,
    output_cif_file: str,
    target_chain: str,
    my_target_sequence: str,
    quiet: bool = False,
):
    blocks = parse_cif_loops_and_keys(input_cif_file)
    if not blocks:
        raise SystemExit(f"无法解析 CIF: {input_cif_file}")

    target_seq = my_target_sequence.upper().replace(" ", "")
    chain_specified = target_chain and str(target_chain).strip()

    if chain_specified:
        entity_id = get_entity_id_for_chain(blocks, target_chain)
        if entity_id is None:
            raise SystemExit(f"未找到链 '{target_chain}' 对应的 entity")
        label_asym = get_label_asym_for_entity(blocks, entity_id)
        if label_asym is None:
            raise SystemExit(f"未找到 entity_id={entity_id} 的 struct_asym.id")
        full_sequence, _ = build_full_sequence_from_entity_poly_seq(blocks, entity_id)
        if not full_sequence:
            raise SystemExit("该链在 entity_poly_seq 中无序列数据")
        range_1based = find_target_in_full(target_seq, full_sequence)
        if range_1based is None:
            # 用 RCSB FASTA 做对应：下载该 PDB 的 FASTA，用链序列匹配 target
            pdbid = Path(input_cif_file).stem.upper().replace(".CIF", "")
            fasta_chains = fetch_pdb_fasta(pdbid)
            fasta_seq = fasta_chains.get(target_chain) or fasta_chains.get(target_chain.upper())
            if not fasta_seq and len(fasta_chains) == 1:
                fasta_seq = next(iter(fasta_chains.values()))
            if fasta_seq:
                range_1based = find_target_in_full(target_seq, fasta_seq)
            if range_1based is None:
                raise SystemExit("目标序列在 CIF 表头完整序列中未找到，且无法通过 shift 对齐；FASTA 对应也未命中。")
    else:
        asym_list = get_all_struct_asym_list(blocks)
        entity_id = label_asym = full_sequence = None
        range_1based = None
        for la, eid in asym_list:
            full, _ = build_full_sequence_from_entity_poly_seq(blocks, eid)
            if not full:
                continue
            r = find_target_in_full(target_seq, full)
            if r is None:
                pdbid = Path(input_cif_file).stem.upper().replace(".CIF", "")
                fasta_chains = fetch_pdb_fasta(pdbid)
                fasta_seq = fasta_chains.get(la) or fasta_chains.get(la.upper()) if la else None
                if not fasta_seq and len(fasta_chains) == 1:
                    fasta_seq = next(iter(fasta_chains.values()))
                if fasta_seq:
                    r = find_target_in_full(target_seq, fasta_seq)
            if r is not None:
                entity_id, label_asym, full_sequence = eid, la, full
                range_1based = r
                target_chain = la
                break
        if entity_id is None or range_1based is None:
            raise SystemExit("未指定链名且遍历所有链后，目标序列在任一链中均未找到。")

    start_seq, end_seq = range_1based

    asite = get_atom_site_parsed(blocks)
    if not asite:
        raise SystemExit("未找到 _atom_site 表")
    site_cols, site_rows = asite

    label_asym_key = "_atom_site.label_asym_id"
    auth_asym_key = "_atom_site.auth_asym_id"
    label_seq_key = "_atom_site.label_seq_id"
    filter_key = label_asym_key if label_asym_key in site_cols else auth_asym_key
    filter_val = label_asym if label_asym_key in site_cols else target_chain

    def row_belongs(r):
        return r.get(filter_key, "").strip() == filter_val

    def row_seq_id(r):
        for key in (label_seq_key, "_atom_site.label_seq_id"):
            if key in r and r[key].strip() not in ("?", "."):
                try:
                    return int(r[key].strip())
                except ValueError:
                    pass
        return None

    selected = [r for r in site_rows if row_belongs(r)]
    if not selected:
        raise SystemExit(f"未找到链 {target_chain} (label_asym={label_asym}) 的原子记录")

    seq_ids = {row_seq_id(r) for r in selected if row_seq_id(r) is not None}
    keep_seq_ids = {sid for sid in seq_ids if start_seq <= sid <= end_seq}
    if not keep_seq_ids:
        raise SystemExit(f"目标序列范围 [label_seq_id] {start_seq}-{end_seq} 在坐标中无对应残基。")

    out_rows = [r for r in selected if row_seq_id(r) in keep_seq_ids]
    output_full_sequence = target_seq
    poly_seq_rows = sequence_to_entity_poly_seq_rows_no_bio(output_full_sequence, entity_id="1")

    data_name = Path(output_cif_file).stem.upper().replace("-", "_")
    entry_id = get_key(blocks, "_entry.id") or data_name[:4]
    seq_repr = repr(output_full_sequence) if len(output_full_sequence) <= 70 else "\n;" + output_full_sequence + "\n;"

    lines = [
        f"data_{data_name}", "#", "_entry.id " + entry_id, "#",
        "loop_", "_entity.id", "_entity.type", "_entity.pdbx_description",
        "1 polymer 'polypeptide(L)'", "#",
        "loop_", "_entity_poly.entity_id", "_entity_poly.type", "_entity_poly.nstd_linkage",
        "_entity_poly.nstd_monomer", "_entity_poly.pdbx_seq_one_letter_code",
        "1 'polypeptide(L)' no no " + seq_repr, "#",
        "loop_", "_entity_poly_seq.entity_id", "_entity_poly_seq.num", "_entity_poly_seq.mon_id", "_entity_poly_seq.hetero",
    ]
    for num, mon_id, hetero in poly_seq_rows:
        lines.append(f"1 {num} {mon_id} {hetero}")
    lines += ["#", "loop_", "_struct_asym.id", "_struct_asym.entity_id", "_struct_asym.details", "A 1 ?", "#"]
    lines.append("loop_")
    for c in site_cols:
        lines.append(c)

    label_seq_col = "_atom_site.label_seq_id"
    has_label_seq_col = label_seq_col in site_cols

    for idx, r in enumerate(out_rows, start=1):
        row = [r.get(c, "?") for c in site_cols]
        orig_label_seq = row_seq_id(r) if has_label_seq_col else None
        for i, col in enumerate(site_cols):
            if col == "_atom_site.id":
                row[i] = str(idx)
            elif col == "_atom_site.label_asym_id":
                row[i] = "A"
            elif col == "_atom_site.auth_asym_id":
                row[i] = target_chain
            elif col == "_atom_site.label_entity_id":
                row[i] = "1"
            elif col == label_seq_col and orig_label_seq is not None:
                row[i] = str(orig_label_seq - start_seq + 1)
        parts = []
        for v in row:
            v = v if v else "?"
            if v in (".", "?") or " " in str(v) or str(v).startswith("_"):
                parts.append(v if v in (".", "?") else repr(v))
            else:
                parts.append(str(v))
        lines.append(" ".join(parts))
    lines.append("#")

    Path(output_cif_file).parent.mkdir(parents=True, exist_ok=True)
    with open(output_cif_file, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")

    if not quiet:
        print(f"已写入: {output_cif_file}")
        print(f"  链: {target_chain} -> entity {entity_id}, label_asym {label_asym}")
        print(f"  表头完整序列长度: {len(full_sequence)}, 目标序列长度: {len(target_seq)}")
        print(f"  使用范围: entity_poly_seq.num {start_seq}-{end_seq}（label_seq_id 已映射为与 target 序列位置 1..L 对应）")
        print(f"  输出 CIF 中完整序列长度: {len(output_full_sequence)}, 原子数: {len(out_rows)}")
    return output_cif_file


def _worker_one(args):
    """多进程 worker：处理单条任务，返回 (index, pdbid, success, error_msg)。"""
    input_cif, output_cif, chain_id, sequence, pdbid, index = args
    try:
        extract_subsequence_cif(input_cif, output_cif, chain_id or "", sequence, quiet=True)
        return (index, pdbid, True, "")
    except (SystemExit, Exception) as e:
        return (index, pdbid, False, str(e))


def run_batch(
    csv_path: str,
    input_dir: str,
    output_dir: str,
    workers: int = 1,
) -> None:
    """
    批量处理 CSV：每行 pdbid, chain_number, chain_id, scope_id, sequence（或含 Target 无 scope_id）。
    输入 CIF: {input_dir}/{pdbid}.cif
    输出命名：若 CSV 有 scope_id 列则 scope 非空用 {pdbid}_{scope_id}.cif，否则 {pdbid}_{chain_id}.cif；
              若 CSV 无 scope_id 列则用 {Target}.cif（Target 列为空时回退为 {pdbid}_{chain_id}.cif）。
    workers: 进程数，<=1 时串行，>1 时多进程。
    """
    import multiprocessing as mp

    input_dir = Path(input_dir)
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    with open(csv_path, "r", encoding="utf-8") as f:
        reader = csv.DictReader(f, skipinitialspace=True)
        fieldnames = list(reader.fieldnames or [])
        rows = list(reader)

    def col(row: dict, *names: str):
        for n in names:
            for k in row:
                if k.strip().lower() == n.lower():
                    return (row.get(k) or "").strip()
        return ""

    has_scope_col = any((k or "").strip().lower() in ("scope_id", "scope") for k in fieldnames)

    tasks = []
    skip_fail = 0
    for i, row in enumerate(rows):
        pdbid = col(row, "pdbid", "pdb_id", "id")
        chain_id = col(row, "chain_id", "chain")
        scope_id = col(row, "scope_id", "scope") if has_scope_col else ""
        sequence = col(row, "sequence", "seq")
        if not pdbid or not sequence:
            print(f"[{i+1}] 跳过: pdbid 或 sequence 为空")
            skip_fail += 1
            continue
        input_cif = input_dir / f"{pdbid}.cif"
        if not input_cif.exists():
            print(f"[{i+1}] {pdbid}: 未找到 {input_cif}")
            skip_fail += 1
            continue
        if has_scope_col:
            if scope_id:
                out_name = f"{pdbid}_{scope_id}.cif"
            else:
                out_name = f"{pdbid}_{chain_id}.cif" if chain_id else f"{pdbid}.cif"
        else:
            target = col(row, "Target", "target")
            out_name = f"{target}.cif" if target else (f"{pdbid}_{chain_id}.cif" if chain_id else f"{pdbid}.cif")
        output_cif = output_dir / out_name
        tasks.append((str(input_cif), str(output_cif), chain_id, sequence, pdbid, i + 1))

    if not tasks:
        print("无有效任务")
        return

    ok = 0
    fail = 0
    if workers <= 1:
        for t in tasks:
            idx, pdbid, success, err = _worker_one(t)
            if success:
                ok += 1
            else:
                fail += 1
                print(f"[{idx}] {pdbid}: 失败 - {err}")
    else:
        workers = min(workers, len(tasks), mp.cpu_count() or 4)
        print(f"多进程批量处理: {len(tasks)} 条, {workers} 进程")
        with mp.Pool(workers) as pool:
            for idx, pdbid, success, err in pool.imap_unordered(_worker_one, tasks, chunksize=1):
                if success:
                    ok += 1
                else:
                    fail += 1
                    print(f"[{idx}] {pdbid}: 失败 - {err}")

    print(f"批量结束: 成功 {ok}, 失败 {fail}" + (f", 跳过 {skip_fail}" if skip_fail else ""))


def main():
    import argparse
    parser = argparse.ArgumentParser(
        description="按目标序列从 CIF 提取链/子序列；支持单条或批量（CSV）。"
    )
    parser.add_argument(
        "csv_or_input",
        nargs="?",
        help="单条模式：input.cif；批量模式：CSV 路径",
    )
    parser.add_argument(
        "output_or_inputdir",
        nargs="?",
        help="单条模式：output.cif；批量模式：CIF 输入目录（存放 {pdbid}.cif）",
    )
    parser.add_argument(
        "chain_or_outputdir",
        nargs="?",
        help="单条模式：chain_id（可选）；批量模式：输出目录",
    )
    parser.add_argument(
        "sequence",
        nargs="?",
        help="单条模式：目标序列（chain 未指定时必填，否则与 chain 二选一）",
    )
    parser.add_argument(
        "-j", "--workers",
        type=int,
        default=1,
        metavar="N",
        help="批量模式下的进程数，默认 1（串行）",
    )
    args = parser.parse_args()

    # 批量：python script.py <csv_path> <input_dir> <output_dir> [-j N]
    if (
        args.csv_or_input
        and args.output_or_inputdir
        and args.chain_or_outputdir
        and args.sequence is None
    ):
        p = Path(args.csv_or_input)
        if p.suffix.lower() == ".csv" or (p.exists() and "csv" in str(p)):
            run_batch(
                args.csv_or_input,
                args.output_or_inputdir,
                args.chain_or_outputdir,
                workers=args.workers,
            )
            return

    # 单条： (input.cif, output.cif [, chain_id], sequence)
    input_cif_file = args.csv_or_input or "./pdb_cif_validation/1CF7.cif"
    output_cif_file = args.output_or_inputdir or "output_subsequence.cif"
    if args.sequence and args.chain_or_outputdir:
        target_chain = args.chain_or_outputdir
        my_target_sequence = args.sequence
    elif args.sequence:
        target_chain = ""
        my_target_sequence = args.sequence
    else:
        target_chain = args.chain_or_outputdir or "B"
        my_target_sequence = "RSKKGDKNGKGLRHFSMKVCEKVQRKGTTSYNEVADELVSEFTNSNNHLAADSAYDQKNIRRRVYDALNVLMAMNIISKEKKEIKWIGLPTNSAQ"

    extract_subsequence_cif(input_cif_file, output_cif_file, target_chain, my_target_sequence)


if __name__ == "__main__":
    main()
