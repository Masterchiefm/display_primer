"""
局部比对脚本 (Smith-Waterman 算法)
将引物序列比对到目标序列上，找到最优局部匹配
"""

import numpy as np
import sys
import io

sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8')

# ── 序列定义 ──
query = "TAGccgactacctggtgggTAgccctcActgcccgcggaAAAAAAAAAAAAAcattacccagaaccgcatctaccgcatc"
target = "atgccgggcttctacgagatcgtgatcaaggtgccgagcgacctggacgagcacctgccgggcatttctgactcgtttgtgaactgggtggccgagaaggaatgggagctgcccccggattctgacatggatcggaatctgatcgagcaggcacccctgaccgtggccgagaagctgcagcgcgacttcctggtccaatggcgccgcgtgagtaaggccccggaggccctcttctttgttcagttcgagaagggcgagagctactttcacctgcacgttctggtcgagaccacgggggtcaagtccatggtgctaggccgcttcctgagtcagattcgggaaaagcttggtccagaccatctacccgcggggtcgagccccaccttgcccaactggttcgcggtgaccaaagacgcggtaatggcgccggcgggggggaacaaggtggtggacgagtgctacatccccaactacctcctgcccaagactcagcccgagctgcagtgggcgtggactaacatggaggagtatataagcgcgtgcttgaacctggccgagcgcaaacggctcgtggcgcagcacctgacccacgtcagccagacgcaggagcagaacaaggagaatctgaaccccaattctgacgcgcccgtgatcaggtcaaaaacctccgcgcgctatatggagctggtcgggtggctggtggaccggggcatcacctccgagaagcagtggatccaggaggaccaggcctcgtacatctccttcaacgccgcctccaactcgcggtcccagatcaaggccgcgctggacaatgccggcaagatcatggcgctgaccaaatccgcgcccgactacctggtggggccctcgctgcccgcggacattacccagaaccgcatctaccgcatcctcgctctcaacggctacgaccctgcctacgccggctccgtctttctcggctgggctcagaaaaagttcgggaaacgcaacaccatctggctgtttggacccgccaccaccggcaagaccaacattgcggaagccatcgcccacgccgtgcccttctacggctgcgtcaactggaccaatgagaactttcccttcaatgattgcgtcgacaagatggtgatctggtgggaggagggcaagatgacggccaaggtcgtggagtccgccaaggccattctcggcggcagcaaggtgcgcgtggaccaaaagtgcaagtcgtccgcccagatcgaccccacccccgtgatcgtcacctccaacaccaacatgtgcgccgtgattgacgggaacagcaccaccttcgagcaccagcagcctctccaggaccggatgtttaagttcgaactcacccgccgtctggagcacgactttggcaaggtgacaaagcaggaagtcaaagagttcttccgctgggccagtgatcacgtgaccgaggtggcgcatgagttttacgtcagaaagggcggagccagcaaaagacccgcccccgatgacgcggataaaagcgagcccaagcgggcctgcccctcagtcgcggatccatcgacgtcagacgcggaaggagctccggtggactttgccgacaggtaccaaaacaaatgttctcgtcacgcgggcatgcttcagatgctgtttccctgcaaaacgtgcgagagaatgaatcagaatttcaacatttgcttcacacacggggtcagagactgctcagagtgtttccccggcgtgtcagaatctcaaccggtcgtcagaaagaggacgtatcggaaactctgtgcgattcatcatctgctggggcgggctcccgagattgcttgctcggcctgcgatctggtcaacgtggacctggatgactgtgtttctgagcaataa"

# ── 打分参数 ──
MATCH    = 3
MISMATCH = -2
GAP_OPEN = -3
GAP_EXT  = -1


def smith_waterman(seq1, seq2, match, mismatch, gap_open, gap_ext):
    m, n = len(seq1), len(seq2)
    H = np.zeros((m + 1, n + 1), dtype=int)
    E = np.full((m + 1, n + 1), -999999, dtype=int)
    F = np.full((m + 1, n + 1), -999999, dtype=int)
    trace = np.zeros((m + 1, n + 1), dtype=int)
    max_score = 0
    max_pos = (0, 0)
    for i in range(1, m + 1):
        for j in range(1, n + 1):
            s = match if seq1[i - 1] == seq2[j - 1] else mismatch
            E[i][j] = max(E[i][j - 1] + gap_ext, H[i][j - 1] + gap_open)
            F[i][j] = max(F[i - 1][j] + gap_ext, H[i - 1][j] + gap_open)
            diag = H[i - 1][j - 1] + s
            H[i][j] = max(0, diag, E[i][j], F[i][j])
            if H[i][j] == 0:
                trace[i][j] = 0
            elif H[i][j] == diag:
                trace[i][j] = 1
            elif H[i][j] == E[i][j]:
                trace[i][j] = 2
            else:
                trace[i][j] = 3
            if H[i][j] > max_score:
                max_score = H[i][j]
                max_pos = (i, j)
    return max_score, max_pos, H, trace


def traceback(seq1, seq2, trace, max_pos):
    aligned1, aligned2, mid = [], [], []
    i, j = max_pos
    while i > 0 and j > 0 and trace[i][j] != 0:
        if trace[i][j] == 1:
            aligned1.append(seq1[i - 1])
            aligned2.append(seq2[j - 1])
            mid.append('|' if seq1[i - 1] == seq2[j - 1] else '.')
            i -= 1
            j -= 1
        elif trace[i][j] == 2:
            aligned1.append('-')
            aligned2.append(seq2[j - 1])
            mid.append(' ')
            j -= 1
        else:
            aligned1.append(seq1[i - 1])
            aligned2.append('-')
            mid.append(' ')
            i -= 1
    return ''.join(reversed(aligned1)), ''.join(reversed(aligned2)), ''.join(reversed(mid)), (i, j)


def build_extended_visual(query, aligned_q, aligned_t, q_start, t_start):
    prefix_q = query[:q_start - 1]
    prefix_t = ' ' * len(prefix_q)
    ext_q = list(prefix_q) + list(aligned_q)
    ext_t = list(prefix_t) + list(aligned_t)

    q_chars, m_chars, t_chars, col_types = [], [], [], []
    for i in range(len(ext_q)):
        q, t = ext_q[i], ext_t[i]
        if t == ' ' and q != ' ' and q != '-':
            q_chars.append(q)
            m_chars.append('^')
            t_chars.append(' ')
            col_types.append('unannealed')
        elif t == '-' and q != '-':
            q_chars.append(q)
            m_chars.append('^')
            t_chars.append(' ')
            col_types.append('ins')
        elif q == '-' and t != '-' and t != ' ':
            q_chars.append('-')
            m_chars.append(' ')
            t_chars.append(t)
            col_types.append('qgap')
        elif q == t:
            q_chars.append(q)
            m_chars.append('|')
            t_chars.append(t)
            col_types.append('match')
        elif t == ' ' and q == ' ':
            q_chars.append(' ')
            m_chars.append(' ')
            t_chars.append(' ')
            col_types.append('blank')
        else:
            q_chars.append(q)
            m_chars.append('^')
            t_chars.append(t)
            col_types.append('mismatch')
    return q_chars, m_chars, t_chars, col_types


def _find_special_regions(q_chars, m_chars, t_chars, col_types):
    regions = []
    i = 0
    while i < len(q_chars):
        if col_types[i] in ('ins', 'mismatch', 'unannealed'):
            start = i
            bases = []
            rtype = col_types[i]
            while i < len(q_chars) and col_types[i] == rtype:
                bases.append(q_chars[i])
                i += 1
            regions.append((start, i, ''.join(bases), rtype))
        else:
            i += 1
    return regions


def _build_anno(q_chars, regions, numbered=True):
    query_line  = ' '.join(q_chars)
    line_len = len(query_line)
    anno_arr = list(' ' * line_len)

    for idx, (start, end, bases, rtype) in enumerate(regions, 1):
        center_pos = start * 2 + (end - 1) * 2
        if numbered:
            label = '<' + bases + '>' + str(idx)
        else:
            label = '<' + bases + '>'
        label_start = max(0, center_pos // 2 - len(label) // 2)
        for j, ch in enumerate(label):
            p = label_start + j
            if 0 <= p < line_len:
                anno_arr[p] = ch

    return ''.join(anno_arr).rstrip()


def format_visual(query, aligned_q, aligned_t, q_start, q_end, t_start, t_end, numbered=True):
    q_chars, m_chars, t_chars, col_types = build_extended_visual(
        query, aligned_q, aligned_t, q_start, t_start
    )

    regions = _find_special_regions(q_chars, m_chars, t_chars, col_types)
    anno_line = _build_anno(q_chars, regions, numbered=numbered)

    query_line  = ' '.join(q_chars)
    mid_line    = ' '.join(m_chars)
    target_line = ' '.join(t_chars)

    q_label = f"Primer {1:>3d}  "
    t_label = f"Seq    {t_start:>3d}  "
    pad = ' ' * len(q_label)

    return (
        f"{pad}{anno_line}\n"
        f"{q_label}{query_line}  {q_end}\n"
        f"{pad}{mid_line}\n"
        f"{t_label}{target_line}  {t_end}"
    )


# ── 3'末端匹配判定参数 ──
MIN_3PRIME_MATCH = 9


def check_3prime_match(aligned_q, aligned_t, midline, n_bases):
    matched = 0
    for k in range(len(midline) - 1, -1, -1):
        if aligned_q[k] != '-' and aligned_t[k] != '-':
            if midline[k] == '|':
                matched += 1
            else:
                break
            if matched >= n_bases:
                break
    return matched


# ── 执行比对 ──
max_score, max_pos, H, trace = smith_waterman(query, target, MATCH, MISMATCH, GAP_OPEN, GAP_EXT)
aligned_q, aligned_t, midline, start_pos = traceback(query, target, trace, max_pos)

q_start = start_pos[0] + 1
q_end = max_pos[0]
t_start = start_pos[1] + 1
t_end = max_pos[1]

three_prime_matched = check_3prime_match(aligned_q, aligned_t, midline, MIN_3PRIME_MATCH)
is_binding_site = three_prime_matched >= MIN_3PRIME_MATCH

print("=" * 70)
print("Local Alignment (Smith-Waterman)")
print("=" * 70)
print(f"Primer (Query):  {query}  ({len(query)} bp)")
print(f"Seq    (Target): {target}  ({len(target)} bp)")
print(f"3'末端连续匹配: {three_prime_matched} bp (要求 >= {MIN_3PRIME_MATCH} bp)")
print(f"结合位点判定: {'PASS - 有效结合位点' if is_binding_site else 'FAIL - 非结合位点'}")
print()

matches_count = midline.count('|')
mismatches_count = midline.count('.')
gaps_q = aligned_q.count('-')
gaps_t = aligned_t.count('-')
total_len = len(aligned_q)
identity = matches_count / total_len * 100 if total_len > 0 else 0

print(f"Best local alignment  Score={max_score}")
print(f"  Query  [{q_start}..{q_end}]")
print(f"  Target [{t_start}..{t_end}]")
print(f"  Identity: {matches_count}/{total_len} ({identity:.1f}%)")
print(f"  Mismatches: {mismatches_count}  |  Query gaps: {gaps_q}  |  Target gaps: {gaps_t}")
print()

q_5 = query[:q_start - 1]
q_3 = query[q_end:]
full_q = q_5 + aligned_q + q_3
full_t = '-' * len(q_5) + aligned_t + '-' * len(q_3)

std_mid = ' ' * len(q_5) + midline
print("Standard alignment:")
print(f"  Q: {full_q}")
print(f"  M: {std_mid}")
print(f"  T: {full_t}")
print()

tech = format_visual(query, aligned_q, aligned_t, q_start, q_end, t_start, t_end, numbered=True)
print("Tech Visual alignment:")
print(tech)
print()

user = format_visual(query, aligned_q, aligned_t, q_start, q_end, t_start, t_end, numbered=False)
print("User Visual alignment:")
print(user)
print()

print("Legend:  | = match    x = mismatch    <>num = insertion/unannealed (primer extra)    - = gap")
print()
if not is_binding_site:
    print(f"*** WARNING: 3'末端连续匹配仅 {three_prime_matched} bp，未达到 {MIN_3PRIME_MATCH} bp 要求，不构成有效结合位点 ***")
