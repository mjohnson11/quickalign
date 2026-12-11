// Pure-JavaScript long-read variant & structural-event caller for Quick Align.
// Operates directly on normalized alignment objects from SimpleGenomeBrowser's `parse_alignments()`.

const COMPLEMENT = { A: "T", T: "A", C: "G", G: "C", N: "N" };

const CODON_TABLE = {
  TTT: "F", TTC: "F", TTA: "L", TTG: "L",
  TCT: "S", TCC: "S", TCA: "S", TCG: "S",
  TAT: "Y", TAC: "Y", TAA: "*", TAG: "*",
  TGT: "C", TGC: "C", TGA: "*", TGG: "W",
  CTT: "L", CTC: "L", CTA: "L", CTG: "L",
  CCT: "P", CCC: "P", CCA: "P", CCG: "P",
  CAT: "H", CAC: "H", CAA: "Q", CAG: "Q",
  CGT: "R", CGC: "R", CGA: "R", CGG: "R",
  ATT: "I", ATC: "I", ATA: "I", ATG: "M",
  ACT: "T", ACC: "T", ACA: "T", ACG: "T",
  AAT: "N", AAC: "N", AAA: "K", AAG: "K",
  AGT: "S", AGC: "S", AGA: "R", AGG: "R",
  GTT: "V", GTC: "V", GTA: "V", GTG: "V",
  GCT: "A", GCC: "A", GCA: "A", GCG: "A",
  GAT: "D", GAC: "D", GAA: "E", GAG: "E",
  GGT: "G", GGC: "G", GGA: "G", GGG: "G"
};

function revComp(seq) {
  let out = "";
  for (let i = seq.length - 1; i >= 0; i--) {
    out += COMPLEMENT[seq[i]] || "N";
  }
  return out;
}

function parseCigarOps(cigar) {
  const ops = [];
  const re = /(\d+)([MIDNSHPX=])/g;
  let m;
  while ((m = re.exec(cigar)) !== null) {
    ops.push({ len: parseInt(m[1], 10), op: m[2] });
  }
  return ops;
}

/**
 * Checks whether a small indel at 1-based `pos` is inside or adjacent to a homopolymer
 * run of length >= `minRun` (default 4) in `refSeq`.
 */
function isHomopolymerContext(refSeq, pos, spanLen, minRun = 4) {
  const lo = Math.max(0, pos - 1 - minRun);
  const hi = Math.min(refSeq.length, pos - 1 + Math.max(1, spanLen) + minRun);
  let run = 1;
  for (let i = lo + 1; i < hi; i++) {
    if (refSeq[i] === refSeq[i - 1] && refSeq[i] !== "N") {
      run++;
      if (run >= minRun) return true;
    } else {
      run = 1;
    }
  }
  return false;
}

function median(nums) {
  if (!nums.length) return 0;
  const s = nums.slice().sort((a, b) => a - b);
  const mid = s.length >> 1;
  return s.length % 2 ? s[mid] : Math.round((s[mid - 1] + s[mid]) / 2);
}

/**
 * Annotates a list of variant objects in place with `gene`, `locusId`, `gene_desc`, and `effect`
 * using the loaded reference sequences and CDS features.
 */
function annotateVariants(variants, seqs, features) {
  const cdsByContig = new Map();
  for (const f of features || []) {
    if (f.type && f.type !== "CDS") continue;
    const c = f.scaffoldId || f.contig;
    if (!c) continue;
    let list = cdsByContig.get(c);
    if (!list) {
      list = [];
      cdsByContig.set(c, list);
    }
    list.push(f);
  }
  for (const list of cdsByContig.values()) {
    list.sort((a, b) => a.begin - b.begin);
  }

  for (const v of variants) {
    const cdsList = cdsByContig.get(v.contig);
    if (!cdsList || cdsList.length === 0) {
      v.gene = "";
      v.locusId = "";
      v.gene_desc = "";
      v.effect = "unannotated";
      continue;
    }

    const vStart = v.pos;
    const vEnd = v.end || v.pos;
    const overlapping = [];
    let nearestLeft = null;
    let nearestRight = null;

    for (const f of cdsList) {
      if (f.end < vStart) {
        nearestLeft = f;
      } else if (f.begin > vEnd) {
        if (!nearestRight) nearestRight = f;
        break;
      } else {
        overlapping.push(f);
      }
    }

    if (overlapping.length === 0) {
      v.gene = "intergenic";
      v.locusId = "";
      v.gene_desc = "";
      const parts = [];
      if (nearestLeft) {
        const d = vStart - nearestLeft.end;
        parts.push(`${d} bp after ${nearestLeft.name || nearestLeft.locusId}`);
      }
      if (nearestRight) {
        const d = nearestRight.begin - vEnd;
        parts.push(`${d} bp before ${nearestRight.name || nearestRight.locusId}`);
      }
      v.effect = parts.length ? `intergenic (${parts.join("; ")})` : "intergenic";
      continue;
    }

    const f = overlapping[0];
    const geneLabel = f.name || f.locusId || "CDS";
    v.gene = overlapping.length > 1
      ? overlapping.map((g) => g.name || g.locusId).join(", ")
      : geneLabel;
    v.locusId = f.locusId || "";
    v.gene_desc = f.desc || "";

    if (v.type === "SNV") {
      const refSeq = seqs[v.contig] || "";
      const isRev = f.strand === "-";
      const cdsOffset = isRev ? (f.end - v.pos) : (v.pos - f.begin);
      const codonStartOffset = cdsOffset - (cdsOffset % 3);
      const framePos = cdsOffset % 3;

      let refCodon = "";
      if (!isRev) {
        const gStart = f.begin - 1 + codonStartOffset;
        if (gStart >= 0 && gStart + 3 <= refSeq.length) {
          refCodon = refSeq.slice(gStart, gStart + 3);
        }
      } else {
        const gEnd = f.end - codonStartOffset;
        if (gEnd - 3 >= 0 && gEnd <= refSeq.length) {
          refCodon = revComp(refSeq.slice(gEnd - 3, gEnd));
        }
      }

      if (refCodon.length === 3) {
        const altCodonBase = isRev ? (COMPLEMENT[v.alt] || "N") : v.alt;
        const altCodon =
          refCodon.slice(0, framePos) + altCodonBase + refCodon.slice(framePos + 1);
        const refAA = CODON_TABLE[refCodon] || "?";
        const altAA = CODON_TABLE[altCodon] || "?";
        const aaPos = Math.floor(cdsOffset / 3) + 1;

        if (refAA === altAA) {
          v.effect = `synonymous (${refAA}${aaPos}${altAA})`;
        } else if (altAA === "*") {
          v.effect = `nonsense (${refAA}${aaPos}*)`;
        } else if (refAA === "*") {
          v.effect = `stop_loss (*${aaPos}${altAA})`;
        } else if (aaPos === 1) {
          v.effect = `start_loss (${refAA}1${altAA})`;
        } else {
          v.effect = `missense (${refAA}${aaPos}${altAA})`;
        }
      } else {
        v.effect = "coding (SNV)";
      }
    } else if (v.type === "INS" || v.type === "DEL" || v.type === "SV_INS" || v.type === "SV_DEL") {
      if (v.type === "SV_DEL" && v.length >= (f.end - f.begin + 1) * 0.5) {
        v.effect = `large deletion (${v.length} bp)`;
      } else if (v.length % 3 === 0) {
        const kind = v.type.includes("INS") ? "insertion" : "deletion";
        v.effect = `in-frame ${kind} (${v.length} bp)`;
      } else {
        v.effect = `frameshift (${v.length} bp)`;
      }
    } else if (v.type === "BREAKPOINT") {
      v.effect = `breakpoint (${v.alt})`;
    } else {
      v.effect = "coding";
    }
  }
}

/**
 * Call SNVs, small indels, large CIGAR SVs, and soft-clip breakpoints from parsed alignments.
 *
 * Returns a permissive raw callset (floor: depth >= 3, alt_reads >= 2, af >= 0.05) so the UI
 * can interactively re-filter by min_depth, min_af, type, homopolymer, and strand bias
 * without re-scanning all reads.
 */
export function call_variants(alignments, seqs, features = [], options = {}) {
  const minSvLen = options.min_sv_len ?? 50;
  const minClipLen = options.min_clip_len ?? 30;
  const floorDepth = 3;
  const floorAlt = 2;
  const floorAf = 0.05;

  // Group primary alignments by contig
  const byContig = new Map();
  for (const a of alignments || []) {
    if (a.is_secondary) continue;
    const contig = a.contig || a.rname;
    if (!contig || !seqs[contig]) continue;
    if (!a.cigar || a.cigar === "*") continue;
    let list = byContig.get(contig);
    if (!list) {
      list = [];
      byContig.set(contig, list);
    }
    list.push(a);
  }

  const rawVariants = [];

  for (const [contig, alns] of byContig.entries()) {
    const refSeq = seqs[contig];
    const refLen = refSeq.length;
    if (!refLen) continue;

    // 1-based difference arrays for strand-specific read depth
    const diffFwd = new Int32Array(refLen + 2);
    const diffRev = new Int32Array(refLen + 2);

    // Tallies: key -> { pos, ..., fwd, rev }
    const snvMap = new Map();
    const indelMap = new Map();
    const largeDels = [];
    const largeIns = [];
    const clipsLeft = [];
    const clipsRight = [];

    for (const a of alns) {
      const isFwd = a.strand !== "-";
      const diffArr = isFwd ? diffFwd : diffRev;
      const ops = parseCigarOps(a.cigar);
      const seq = a.seq && a.seq !== "*" ? a.seq : null;

      let refPos = a.start;
      let qPos = 0;

      for (let oi = 0; oi < ops.length; oi++) {
        const { len, op } = ops[oi];

        if (op === "M" || op === "=" || op === "X") {
          const spanStart = Math.max(1, refPos);
          const spanEnd = Math.min(refLen + 1, refPos + len);
          if (spanStart < spanEnd) {
            diffArr[spanStart] += 1;
            diffArr[spanEnd] -= 1;
          }

          if (seq) {
            for (let i = 0; i < len; i++) {
              const p = refPos + i;
              if (p < 1 || p > refLen) continue;
              const qBase = seq[qPos + i];
              const rBase = refSeq[p - 1];
              if (
                qBase &&
                qBase !== rBase &&
                (qBase === "A" || qBase === "C" || qBase === "G" || qBase === "T") &&
                (rBase === "A" || rBase === "C" || rBase === "G" || rBase === "T")
              ) {
                const key = (p << 2) | (qBase === "A" ? 0 : qBase === "C" ? 1 : qBase === "G" ? 2 : 3);
                let rec = snvMap.get(key);
                if (!rec) {
                  rec = { pos: p, ref: rBase, alt: qBase, fwd: 0, rev: 0 };
                  snvMap.set(key, rec);
                }
                if (isFwd) rec.fwd++;
                else rec.rev++;
              }
            }
          }
          refPos += len;
          qPos += len;
        } else if (op === "D") {
          // Include spanning deletion in depth so AF = del_count / depth stays <= 1
          const spanStart = Math.max(1, refPos);
          const spanEnd = Math.min(refLen + 1, refPos + len);
          if (spanStart < spanEnd) {
            diffArr[spanStart] += 1;
            diffArr[spanEnd] -= 1;
          }

          if (len < minSvLen) {
            // Left-normalize small deletion
            let dPos = refPos;
            while (
              dPos > 1 &&
              dPos - 1 + len <= refLen &&
              refSeq[dPos - 2] === refSeq[dPos - 2 + len]
            ) {
              dPos--;
            }
            const key = `D:${dPos}:${len}`;
            let rec = indelMap.get(key);
            if (!rec) {
              const delSeq = refSeq.slice(Math.max(0, dPos - 1), Math.min(refLen, dPos - 1 + len));
              rec = { pos: dPos, end: dPos + len - 1, type: "DEL", ref: delSeq, alt: "-", length: len, fwd: 0, rev: 0 };
              indelMap.set(key, rec);
            }
            if (isFwd) rec.fwd++;
            else rec.rev++;
          } else {
            largeDels.push({ start: refPos, end: refPos + len - 1, len, isFwd });
          }
          refPos += len;
        } else if (op === "I") {
          if (len < minSvLen) {
            let insSeq = seq ? seq.slice(qPos, qPos + len) : "N".repeat(len);
            let iPos = refPos;
            // Left-normalize small insertion
            while (
              iPos > 1 &&
              insSeq.length > 0 &&
              insSeq[insSeq.length - 1] === refSeq[iPos - 2]
            ) {
              insSeq = insSeq[insSeq.length - 1] + insSeq.slice(0, -1);
              iPos--;
            }
            const key = `I:${iPos}:${insSeq}`;
            let rec = indelMap.get(key);
            if (!rec) {
              rec = { pos: iPos, end: iPos, type: "INS", ref: "-", alt: insSeq, length: len, fwd: 0, rev: 0 };
              indelMap.set(key, rec);
            }
            if (isFwd) rec.fwd++;
            else rec.rev++;
          } else {
            const insPreview = seq ? seq.slice(qPos, qPos + Math.min(len, 40)) : "";
            largeIns.push({ pos: refPos, len, preview: insPreview, isFwd });
          }
          qPos += len;
        } else if (op === "S") {
          if (len >= minClipLen) {
            if (oi === 0) {
              clipsLeft.push({ pos: a.start, len, isFwd });
            } else if (oi === ops.length - 1) {
              clipsRight.push({ pos: refPos, len, isFwd });
            }
          }
          qPos += len;
        } else if (op === "N") {
          refPos += len;
        }
        // H / P consume neither ref nor query SEQ
      }
    }

    // Prefix-sum coverage arrays in-place
    for (let i = 1; i <= refLen; i++) {
      diffFwd[i] += diffFwd[i - 1];
      diffRev[i] += diffRev[i - 1];
    }

    // 1. Emit SNVs
    for (const rec of snvMap.values()) {
      const altReads = rec.fwd + rec.rev;
      if (altReads < floorAlt) continue;
      const dFwd = diffFwd[rec.pos];
      const dRev = diffRev[rec.pos];
      const depth = dFwd + dRev;
      if (depth < floorDepth) continue;
      const af = altReads / depth;
      if (af < floorAf) continue;
      const strandBias = dFwd >= 3 && dRev >= 3 && (rec.fwd === 0 || rec.rev === 0);

      rawVariants.push({
        contig,
        pos: rec.pos,
        end: rec.pos,
        type: "SNV",
        ref: rec.ref,
        alt: rec.alt,
        length: 1,
        af,
        alt_reads: altReads,
        depth,
        alt_fwd: rec.fwd,
        alt_rev: rec.rev,
        depth_fwd: dFwd,
        depth_rev: dRev,
        homopolymer: false,
        strand_bias: strandBias
      });
    }

    // 2. Emit small indels
    for (const rec of indelMap.values()) {
      const altReads = rec.fwd + rec.rev;
      if (altReads < floorAlt) continue;
      const p = Math.max(1, Math.min(refLen, rec.pos));
      const dFwd = diffFwd[p];
      const dRev = diffRev[p];
      const depth = Math.max(altReads, dFwd + dRev);
      if (depth < floorDepth) continue;
      const af = Math.min(1, altReads / depth);
      if (af < floorAf) continue;
      const strandBias = dFwd >= 3 && dRev >= 3 && (rec.fwd === 0 || rec.rev === 0);
      const homopolymer = isHomopolymerContext(refSeq, p, rec.length, 4);

      rawVariants.push({
        contig,
        pos: rec.pos,
        end: rec.end,
        type: rec.type,
        ref: rec.ref,
        alt: rec.alt,
        length: rec.length,
        af,
        alt_reads: altReads,
        depth,
        alt_fwd: rec.fwd,
        alt_rev: rec.rev,
        depth_fwd: dFwd,
        depth_rev: dRev,
        homopolymer,
        strand_bias: strandBias
      });
    }

    // 3. Cluster & emit large CIGAR deletions (>= minSvLen)
    if (largeDels.length >= floorAlt) {
      largeDels.sort((a, b) => a.start - b.start);
      const clusters = [];
      for (const item of largeDels) {
        let placed = false;
        for (let ci = clusters.length - 1; ci >= 0; ci--) {
          const cl = clusters[ci];
          if (item.start - cl.refStart > 50) break;
          const tol = Math.max(25, Math.round(cl.refLen * 0.15));
          if (Math.abs(item.start - cl.refStart) <= tol && Math.abs(item.end - cl.refEnd) <= tol) {
            cl.items.push(item);
            placed = true;
            break;
          }
        }
        if (!placed) {
          clusters.push({ refStart: item.start, refEnd: item.end, refLen: item.len, items: [item] });
        }
      }
      for (const cl of clusters) {
        if (cl.items.length < floorAlt) continue;
        const pos = median(cl.items.map((x) => x.start));
        const end = median(cl.items.map((x) => x.end));
        const len = Math.max(1, end - pos + 1);
        const fwd = cl.items.filter((x) => x.isFwd).length;
        const rev = cl.items.length - fwd;
        const p = Math.max(1, Math.min(refLen, pos));
        const dFwd = diffFwd[p];
        const dRev = diffRev[p];
        const depth = Math.max(cl.items.length, dFwd + dRev);
        if (depth < floorDepth) continue;
        const af = Math.min(1, cl.items.length / depth);
        if (af < floorAf) continue;
        const strandBias = dFwd >= 3 && dRev >= 3 && (fwd === 0 || rev === 0);

        rawVariants.push({
          contig,
          pos,
          end,
          type: "SV_DEL",
          ref: `<DEL:${len}bp>`,
          alt: "-",
          length: len,
          af,
          alt_reads: cl.items.length,
          depth,
          alt_fwd: fwd,
          alt_rev: rev,
          depth_fwd: dFwd,
          depth_rev: dRev,
          homopolymer: false,
          strand_bias: strandBias
        });
      }
    }

    // 4. Cluster & emit large CIGAR insertions (>= minSvLen)
    if (largeIns.length >= floorAlt) {
      largeIns.sort((a, b) => a.pos - b.pos);
      const clusters = [];
      for (const item of largeIns) {
        let placed = false;
        for (let ci = clusters.length - 1; ci >= 0; ci--) {
          const cl = clusters[ci];
          if (item.pos - cl.refPos > 50) break;
          const lenTol = Math.max(25, Math.round(cl.refLen * 0.25));
          if (Math.abs(item.pos - cl.refPos) <= 25 && Math.abs(item.len - cl.refLen) <= lenTol) {
            cl.items.push(item);
            placed = true;
            break;
          }
        }
        if (!placed) {
          clusters.push({ refPos: item.pos, refLen: item.len, items: [item] });
        }
      }
      for (const cl of clusters) {
        if (cl.items.length < floorAlt) continue;
        const pos = median(cl.items.map((x) => x.pos));
        const len = median(cl.items.map((x) => x.len));
        const fwd = cl.items.filter((x) => x.isFwd).length;
        const rev = cl.items.length - fwd;
        const p = Math.max(1, Math.min(refLen, pos));
        const dFwd = diffFwd[p];
        const dRev = diffRev[p];
        const depth = Math.max(cl.items.length, dFwd + dRev);
        if (depth < floorDepth) continue;
        const af = Math.min(1, cl.items.length / depth);
        if (af < floorAf) continue;
        const strandBias = dFwd >= 3 && dRev >= 3 && (fwd === 0 || rev === 0);

        rawVariants.push({
          contig,
          pos,
          end: pos,
          type: "SV_INS",
          ref: "-",
          alt: `<INS:${len}bp>`,
          length: len,
          af,
          alt_reads: cl.items.length,
          depth,
          alt_fwd: fwd,
          alt_rev: rev,
          depth_fwd: dFwd,
          depth_rev: dRev,
          homopolymer: false,
          strand_bias: strandBias
        });
      }
    }

    // 5. Cluster & emit soft-clip breakpoints (left & right separately)
    for (const [side, clipList] of [["left", clipsLeft], ["right", clipsRight]]) {
      if (clipList.length < floorAlt) continue;
      clipList.sort((a, b) => a.pos - b.pos);
      let cl = [clipList[0]];
      const finishCluster = (items) => {
        if (items.length < floorAlt) return;
        const pos = median(items.map((x) => x.pos));
        const medClip = median(items.map((x) => x.len));
        const fwd = items.filter((x) => x.isFwd).length;
        const rev = items.length - fwd;
        // Depth just inside the aligned side of the breakpoint
        const probePos = Math.max(1, Math.min(refLen, side === "left" ? pos + 5 : pos - 5));
        const dFwd = diffFwd[probePos];
        const dRev = diffRev[probePos];
        const depth = Math.max(items.length, dFwd + dRev);
        if (depth < floorDepth) return;
        const af = Math.min(1, items.length / depth);
        if (af < floorAf) return;
        const strandBias = dFwd >= 3 && dRev >= 3 && (fwd === 0 || rev === 0);

        rawVariants.push({
          contig,
          pos,
          end: pos,
          type: "BREAKPOINT",
          ref: "-",
          alt: `${side} clip (~${medClip}bp)`,
          length: medClip,
          af,
          alt_reads: items.length,
          depth,
          alt_fwd: fwd,
          alt_rev: rev,
          depth_fwd: dFwd,
          depth_rev: dRev,
          homopolymer: false,
          strand_bias: strandBias
        });
      };

      for (let i = 1; i < clipList.length; i++) {
        if (clipList[i].pos - cl[cl.length - 1].pos <= 10) {
          cl.push(clipList[i]);
        } else {
          finishCluster(cl);
          cl = [clipList[i]];
        }
      }
      finishCluster(cl);
    }
  }

  // Sort by contig, then position, then AF descending
  rawVariants.sort((a, b) => {
    if (a.contig !== b.contig) return a.contig.localeCompare(b.contig);
    if (a.pos !== b.pos) return a.pos - b.pos;
    return b.af - a.af;
  });

  annotateVariants(rawVariants, seqs, features);
  return rawVariants;
}

/**
 * Apply interactive user filters to the raw callset.
 */
export function filter_variants(rawVariants, filters = {}) {
  const minDepth = filters.min_depth ?? 10;
  const minAf = filters.min_af ?? 0.15;
  const minAltReads = filters.min_alt_reads ?? 3;
  const hideHomopolymers = filters.hide_homopolymers ?? true;
  const requireBothStrands = filters.require_both_strands ?? false;
  const allowedTypes = filters.types ? new Set(filters.types) : null;
  const searchQuery = (filters.search || "").trim().toLowerCase();

  return rawVariants.filter((v) => {
    if (v.depth < minDepth) return false;
    if (v.af < minAf) return false;
    if (v.alt_reads < minAltReads) return false;
    if (hideHomopolymers && v.homopolymer) return false;
    if (requireBothStrands && v.strand_bias) return false;
    if (allowedTypes && !allowedTypes.has(v.type)) return false;
    if (searchQuery) {
      const hay = `${v.contig} ${v.pos} ${v.type} ${v.ref} ${v.alt} ${v.gene} ${v.effect} ${v.gene_desc}`.toLowerCase();
      if (!hay.includes(searchQuery)) return false;
    }
    return true;
  });
}

/**
 * Format filtered variants as a TSV string.
 */
export function variants_to_tsv(variants) {
  const header = [
    "contig",
    "pos",
    "end",
    "type",
    "ref",
    "alt",
    "length",
    "af",
    "alt_reads",
    "depth",
    "alt_fwd",
    "alt_rev",
    "depth_fwd",
    "depth_rev",
    "homopolymer",
    "strand_bias",
    "gene",
    "effect",
    "gene_desc"
  ];
  const lines = [header.join("\t")];
  for (const v of variants) {
    lines.push([
      v.contig,
      v.pos,
      v.end,
      v.type,
      v.ref,
      v.alt,
      v.length,
      v.af.toFixed(4),
      v.alt_reads,
      v.depth,
      v.alt_fwd,
      v.alt_rev,
      v.depth_fwd,
      v.depth_rev,
      v.homopolymer ? "true" : "false",
      v.strand_bias ? "true" : "false",
      v.gene || "",
      v.effect || "",
      (v.gene_desc || "").replace(/[\t\r\n]+/g, " ")
    ].join("\t"));
  }
  return lines.join("\n") + "\n";
}
