import * as d3 from "https://cdn.jsdelivr.net/npm/d3@7/+esm";
import Aioli from "https://cdn.jsdelivr.net/npm/@biowasm/aioli@3/+esm";
import {
  SimpleGenomeBrowser,
  baseFeatureTrack,
  staticFeatureData,
  gbTrack,
  gffTrack,
  seqTrack,
  alignmentTrack,
  parse_genbank,
  parse_fasta,
  parse_gff,
  parse_alignments,
  filter_alignments,
  assign_subtracks
} from "https://cdn.jsdelivr.net/gh/mjohnson11/SimpleGenomeBrowser@v1.0.1/index.js";
import {
  call_variants,
  filter_variants,
  variants_to_tsv
} from "./variant_caller.js";

const VARIANT_COLORS = {
  SNV: "#d62728",
  INS: "#1f77b4",
  DEL: "#ff7f0e",
  SV_DEL: "#9467bd",
  SV_INS: "#17becf",
  BREAKPOINT: "#2ca02c"
};

let current_browser = null;
let current_alignment_track = null;
let current_variant_track = null;
let current_alignment_sam = null;
let current_parsed_alignments = [];
let current_filtered_alignments = [];
let current_features = [];
let current_raw_variants = [];
let current_filtered_variants = [];
let mut_sort_col = "pos";
let mut_sort_asc = true;
let aioli_cli = null;

function escape_html(str) {
  return String(str ?? "")
    .replace(/&/g, "&amp;")
    .replace(/</g, "&lt;")
    .replace(/>/g, "&gt;")
    .replace(/"/g, "&quot;");
}

function truncate_seq(seq, maxLen = 22) {
  const s = String(seq ?? "");
  return s.length > maxLen ? s.slice(0, maxLen) + "..." : s;
}

/**
 * Lightweight lollipop / span track for called mutations.
 */
class variantTrack extends baseFeatureTrack {
  constructor(sgb, name, config = {}, variants = []) {
    super(sgb, name, Object.assign({ load_threshold: Infinity }, config), "contig", "pos", "end", "id");
    this.track_h = config.track_h ?? 56;
    this.data_name = this.name + "_data";
    this.update_track_height(this.track_h + this.title_h);
    this.set_variants(variants);
  }

  set_variants(variants) {
    const rows = (variants || []).map((v, idx) => Object.assign({ id: `var_${idx}` }, v));
    this.data = new staticFeatureData(this.sgb, this.data_name, rows, {
      contig_col: "contig",
      start_col: "pos",
      end_col: "end"
    });
    this.data.filter_by_contig();
    this.data.update_data();
  }

  load_region() {
    const self = this;
    self.g.selectAll("*").remove();
    const rows = self.get_rows();
    const h = self.track_h;
    const baseY = h - 6;
    const topPad = 10;
    const stemMax = Math.max(10, baseY - topPad);

    // Baseline
    self.g.append("line")
      .attr("x1", 0)
      .attr("x2", self.sgb.display_w)
      .attr("y1", baseY)
      .attr("y2", baseY)
      .attr("stroke", "#cbd5e1")
      .attr("stroke-width", 1);

    for (const v of rows) {
      const color = VARIANT_COLORS[v.type] || "#444";
      const [x1, x2] = self.sgb.get_feature_pixel_position(v.pos, v.end || v.pos);
      if (x2 < -10 || x1 > self.sgb.display_w + 10) continue;

      const yTop = baseY - Math.max(0.1, Math.min(1, v.af)) * stemMax;
      const itemG = self.g.append("g").style("cursor", "pointer");

      if (v.type === "SV_DEL" && x2 - x1 > 4) {
        itemG.append("rect")
          .attr("x", x1)
          .attr("y", yTop)
          .attr("width", Math.max(3, x2 - x1))
          .attr("height", baseY - yTop)
          .attr("fill", color)
          .attr("fill-opacity", 0.25)
          .attr("stroke", color)
          .attr("stroke-width", 1.2);
      } else {
        itemG.append("line")
          .attr("x1", x1)
          .attr("x2", x1)
          .attr("y1", baseY)
          .attr("y2", yTop)
          .attr("stroke", color)
          .attr("stroke-width", 1.8);

        itemG.append("circle")
          .attr("cx", x1)
          .attr("cy", yTop)
          .attr("r", 4.5)
          .attr("fill", color)
          .attr("stroke", "#fff")
          .attr("stroke-width", 1);
      }

      itemG
        .on("mouseenter", (event) => {
          const flags = [];
          if (v.homopolymer) flags.push("homopolymer");
          if (v.strand_bias) flags.push("strand bias");
          self.sgb.show_tooltip(
            event.pageX,
            event.pageY,
            `<div class="gene_tooltip">
              <p><strong>${escape_html(v.type)}</strong> at <strong>${v.pos.toLocaleString()}</strong>${v.end > v.pos ? `..${v.end.toLocaleString()}` : ""}</p>
              <p><strong>Change:</strong> <code>${escape_html(truncate_seq(v.ref, 20))} &rarr; ${escape_html(truncate_seq(v.alt, 20))}</code></p>
              <p><strong>AF:</strong> ${(v.af * 100).toFixed(1)}% (${v.alt_reads}/${v.depth}; +${v.alt_fwd}/-${v.alt_rev})</p>
              <p><strong>Gene:</strong> ${escape_html(v.gene || "-")} &middot; ${escape_html(v.effect || "")}</p>
              ${flags.length ? `<p style="color:#b45309;"><strong>Flags:</strong> ${flags.join(", ")}</p>` : ""}
            </div>`
          );
        })
        .on("mousemove", (event) => {
          self.sgb.move_tooltip(event.pageX, event.pageY);
        })
        .on("mouseleave", () => {
          self.sgb.hide_tooltip();
        })
        .on("click", () => {
          jump_to_variant(v);
        });
    }
  }
}

function show_status(message) {
  const statusDiv = d3.select("#loading_status");
  const errorDiv = d3.select("#error_message");
  statusDiv.style("display", "block");
  d3.select("#status_text").html(message);
  errorDiv.style("display", "none");
}

function show_error(message) {
  const errorDiv = d3.select("#error_message");
  const statusDiv = d3.select("#loading_status");
  errorDiv.style("display", "block");
  d3.select("#error_text").html(message);
  statusDiv.style("display", "none");
}

function hide_status() {
  d3.select("#loading_status").style("display", "none");
}

function detect_file_type(filename) {
  const lower = filename.toLowerCase();
  const base = lower.endsWith(".gz") ? lower.slice(0, -3) : lower;
  const ext = base.split(".").pop();
  if (["gbff", "gb", "genbank", "gbk"].includes(ext)) return "genbank";
  if (["fasta", "fa", "fna"].includes(ext)) return "fasta";
  if (["gff", "gff3"].includes(ext)) return "gff";
  if (["fastq", "fq"].includes(ext)) return "fastq";
  if (ext === "sam") return "sam";
  return null;
}

function is_gzipped(filename) {
  return filename.toLowerCase().endsWith(".gz");
}

function reset_mutations_ui() {
  current_raw_variants = [];
  current_filtered_variants = [];
  if (current_variant_track) {
    try { current_variant_track.remove_track(); } catch (_) {}
    current_variant_track = null;
  }
  d3.select("#mutations_panel").style("display", "none");
  d3.select("#mut_table_body").html("");
  d3.select("#mut_count_badge").text("0");
}

/**
 * Build a SimpleGenomeBrowser instance from parsed `{ seqs, circular_contigs, features, aa_seqs }`.
 */
function build_browser({ seqs, circular_contigs, features, aa_seqs }, strain_name) {
  const b_div = d3.select("#browser_div");
  b_div.html("");
  reset_mutations_ui();

  // Ensure uppercase sequences for fast mismatch comparison
  for (const key of Object.keys(seqs)) {
    seqs[key] = seqs[key].toUpperCase();
  }

  const url_params = new URLSearchParams(window.location.search);
  const starting_contig = url_params.get("contig") || null;
  const starting_domain = (url_params.has("start") && url_params.has("end"))
    ? [parseInt(url_params.get("start"), 10), parseInt(url_params.get("end"), 10)]
    : [1, 25000];

  const sgb = new SimpleGenomeBrowser(seqs, circular_contigs, b_div, {
    orgId: strain_name,
    starting_contig,
    starting_domain,
    aa_seqs
  });

  current_features = Array.isArray(features) ? features.slice() : [];

  if (features && features.length > 0) {
    const genes = new gbTrack(sgb, "Genes", { load_threshold: 10000000 }, features, "CDS");
    sgb.add_track(genes);
  }

  const seq_track = new seqTrack(sgb, "Sequence");
  sgb.add_track(seq_track);

  current_browser = sgb;
  current_alignment_track = null;
  current_variant_track = null;
  return sgb;
}

function get_reference_fasta() {
  if (!current_browser || !current_browser.seqs) {
    throw new Error("No reference genome loaded");
  }
  let fasta = "";
  for (const [contig_name, sequence] of Object.entries(current_browser.seqs)) {
    fasta += `>${contig_name}\n${sequence}\n`;
  }
  return fasta;
}

async function initialize_aioli() {
  if (aioli_cli) return aioli_cli;
  show_status("Initializing minimap2 WebAssembly module...");
  aioli_cli = await new Aioli(["minimap2/2.22"], { printInterleaved: false });
  return aioli_cli;
}

/**
 * Stream-decompress (if `.gz`) and extract up to `read_limit` reads of length >= `min_seq_length`
 * directly in JavaScript using `DecompressionStream` so we don't have to decompress or mount
 * entire multi-megabyte FASTQ files into WASM when `read_limit` is set.
 */
async function prepare_reads_text(blob, filename, read_limit = null, min_seq_length = 0) {
  const file_type = detect_file_type(filename);
  const is_fastq = file_type === "fastq";
  const lines_per_record = is_fastq ? 4 : 2;

  let byteStream = blob.stream();
  if (is_gzipped(filename)) {
    if (typeof DecompressionStream === "undefined") {
      throw new Error("Browser does not support DecompressionStream for .gz files");
    }
    byteStream = byteStream.pipeThrough(new DecompressionStream("gzip"));
  }

  const textStream = byteStream.pipeThrough(new TextDecoderStream());
  const reader = textStream.getReader();

  const kept_records = [];
  let kept_count = 0;
  let leftover = "";
  let record_lines = [];

  try {
    while (true) {
      const { value, done } = await reader.read();
      if (done) break;

      const chunk = leftover + value;
      const lines = chunk.split(/\r?\n/);
      leftover = lines.pop();

      for (let i = 0; i < lines.length; i++) {
        const line = lines[i];
        if (record_lines.length === 0 && !line) continue;
        record_lines.push(line);

        if (record_lines.length === lines_per_record) {
          const seq_len = (record_lines[1] || "").length;
          if (seq_len >= min_seq_length) {
            kept_records.push(record_lines.join("\n"));
            kept_count++;
            if (read_limit && kept_count >= read_limit) {
              await reader.cancel();
              return { text: kept_records.join("\n") + "\n", count: kept_count, ext: is_fastq ? "fastq" : "fasta" };
            }
          }
          record_lines = [];
        }
      }
    }

    if (leftover) {
      record_lines.push(leftover);
      if (record_lines.length === lines_per_record) {
        const seq_len = (record_lines[1] || "").length;
        if (seq_len >= min_seq_length) {
          kept_records.push(record_lines.join("\n"));
          kept_count++;
        }
      }
    }
  } finally {
    try { reader.releaseLock(); } catch (_) {}
  }

  return { text: kept_records.join("\n") + "\n", count: kept_count, ext: is_fastq ? "fastq" : "fasta" };
}

async function run_minimap2_alignment(reference_fasta, reads_blob, filename, preset_mode = "map-ont", read_limit = null, min_seq_length = 0) {
  show_status(
    `Preparing reads from <strong>${filename}</strong>${read_limit ? ` (first ${read_limit.toLocaleString()} reads)` : ""}...`
  );
  const { text: reads_text, count: num_reads, ext } = await prepare_reads_text(
    reads_blob,
    filename,
    read_limit,
    min_seq_length
  );

  const cli = await initialize_aioli();

  show_status(`Aligning ${num_reads.toLocaleString()} reads with <strong>minimap2 (${preset_mode})</strong>...`);
  const ref_file = new File([new Blob([reference_fasta], { type: "text/plain" })], "reference.fa", { type: "text/plain" });
  const reads_file = new File([new Blob([reads_text], { type: "text/plain" })], `reads.${ext}`, { type: "text/plain" });

  const [ref_path, reads_path] = await cli.mount([ref_file, reads_file]);
  const result = await cli.exec(`minimap2 -a -x ${preset_mode} --sam-hit-only --secondary=no ${ref_path} ${reads_path}`);
  return result.stdout;
}

/**
 * Find a genomic window with dense alignments so the user immediately sees aligned reads.
 */
function find_best_alignment_window(alignments, sgb) {
  if (!alignments || alignments.length === 0) return null;

  const by_contig = {};
  for (const a of alignments) {
    if (!by_contig[a.rname]) by_contig[a.rname] = [];
    by_contig[a.rname].push(a);
  }

  const window_size = 20000;
  let best_contig = sgb.contig;
  let best_start = 1;
  let best_score = -1;

  for (const [contig, list] of Object.entries(by_contig)) {
    if (!sgb.seqs[contig]) continue;
    const sorted = [...list].sort((a, b) => a.pos - b.pos);
    let right_idx = 0;
    for (let left_idx = 0; left_idx < sorted.length; left_idx++) {
      const w_start = sorted[left_idx].pos;
      const w_end = w_start + window_size;
      while (right_idx < sorted.length && sorted[right_idx].pos <= w_end) {
        right_idx++;
      }
      const count_in_win = right_idx - left_idx;
      if (count_in_win > best_score) {
        best_score = count_in_win;
        best_contig = contig;
        best_start = Math.max(1, w_start - 1000);
      }
    }
  }

  const contig_len = sgb.seqs[best_contig].length;
  const best_end = Math.min(contig_len, best_start + window_size);
  return { contig: best_contig, domain: [best_start, Math.max(best_start + 500, best_end)] };
}

function apply_filters_and_render(jump_to_best = false) {
  if (!current_browser || current_parsed_alignments.length === 0) return;

  const min_mapq = parseInt(d3.select("#min_mapq").node()?.value || 0, 10);
  const min_seq_length = parseInt(d3.select("#min_seq_length").node()?.value || 0, 10);

  const filtered = filter_alignments(current_parsed_alignments, min_mapq, min_seq_length);
  current_filtered_alignments = filtered;
  assign_subtracks(filtered);

  if (current_alignment_track && current_browser.tracks[current_alignment_track.name]) {
    current_alignment_track.set_alignments(filtered);
  } else {
    current_alignment_track = new alignmentTrack(
      current_browser,
      "Read Alignments",
      { block_h: 14, max_subtracks: 25 },
      filtered
    );
    current_browser.add_track(current_alignment_track);
  }

  let target_region = null;
  if (jump_to_best && filtered.length > 0) {
    target_region = find_best_alignment_window(filtered, current_browser);
  }

  current_browser.display_region(target_region);
  show_status(
    `Showing <strong>${filtered.length.toLocaleString()}</strong> aligned segments (from ${current_parsed_alignments.length.toLocaleString()} total mapped). Hover or click any read for details.`
  );
  setTimeout(hide_status, 4500);

  // If mutation calling panel is already open, refresh calls with the newly filtered alignments
  if (d3.select("#mutations_panel").style("display") !== "none") {
    run_mutation_calling();
  }
}

function display_alignment_results(alignment_text, jump_to_best = true, format = "auto") {
  current_alignment_sam = alignment_text;
  current_parsed_alignments = parse_alignments(alignment_text, format);
  d3.select("#download_sam_btn").style("display", "inline-block");
  d3.select("#call_mutations_btn").style("display", "inline-block");
  apply_filters_and_render(jump_to_best);
}

function download_alignment_results() {
  if (!current_alignment_sam) {
    show_error("No alignment results available");
    return;
  }
  const strain_name = current_browser?.config?.orgId || "alignment";
  const blob = new Blob([current_alignment_sam], { type: "text/plain" });
  const url = URL.createObjectURL(blob);
  const a = document.createElement("a");
  a.href = url;
  a.download = `${strain_name}_alignments.sam`;
  document.body.appendChild(a);
  a.click();
  document.body.removeChild(a);
  URL.revokeObjectURL(url);
}

// =========================================================================
// Mutation Calling & Interactive Results Table
// =========================================================================

function jump_to_variant(v) {
  if (!current_browser || !v) return;
  const contigLen = current_browser.seqs[v.contig]?.length || v.pos + 500;
  const endPos = v.end || v.pos;
  const span = Math.max(1, endPos - v.pos);
  const pad = Math.max(250, Math.round(span * 1.5));
  const lo = Math.max(1, v.pos - pad);
  const hi = Math.min(contigLen, endPos + pad);
  current_browser.display_region({ contig: v.contig, domain: [lo, Math.max(lo + 50, hi)] });
}

function read_mutation_filters() {
  const min_af = parseFloat(d3.select("#mut_min_af").node()?.value ?? "0.15");
  const min_depth = parseInt(d3.select("#mut_min_depth").node()?.value ?? "10", 10);
  const min_alt_reads = parseInt(d3.select("#mut_min_alt").node()?.value ?? "3", 10);
  const hide_homopolymers = Boolean(d3.select("#mut_hide_homopolymer").node()?.checked);
  const require_both_strands = Boolean(d3.select("#mut_both_strands").node()?.checked);
  const search = d3.select("#mut_search").node()?.value || "";
  const types = [];
  d3.selectAll(".mut-type-cb").each(function() {
    if (this.checked) types.push(this.value);
  });
  return {
    min_af: Number.isNaN(min_af) ? 0.15 : min_af,
    min_depth: Number.isNaN(min_depth) ? 10 : min_depth,
    min_alt_reads: Number.isNaN(min_alt_reads) ? 3 : min_alt_reads,
    hide_homopolymers,
    require_both_strands,
    types,
    search
  };
}

function sort_variants(list) {
  const col = mut_sort_col;
  const dir = mut_sort_asc ? 1 : -1;
  return list.slice().sort((a, b) => {
    const va = a[col];
    const vb = b[col];
    if (typeof va === "number" && typeof vb === "number") {
      return (va - vb) * dir;
    }
    return String(va ?? "").localeCompare(String(vb ?? "")) * dir;
  });
}

function render_mutation_table() {
  const tbody = d3.select("#mut_table_body");
  tbody.html("");

  const sorted = sort_variants(current_filtered_variants);
  d3.select("#mut_count_badge").text(
    `${sorted.length.toLocaleString()} shown / ${current_raw_variants.length.toLocaleString()} candidate`
  );

  if (sorted.length === 0) {
    tbody.append("tr")
      .append("td")
      .attr("colspan", 9)
      .style("text-align", "center")
      .style("padding", "16px")
      .style("color", "#64748b")
      .text("No mutations match the current filters.");
    return;
  }

  for (const v of sorted) {
    const tr = tbody.append("tr").on("click", () => jump_to_variant(v));
    const color = VARIANT_COLORS[v.type] || "#444";

    tr.append("td").text(v.contig);
    tr.append("td").attr("class", "mut-mono").text(
      v.end > v.pos ? `${v.pos.toLocaleString()}..${v.end.toLocaleString()}` : v.pos.toLocaleString()
    );
    tr.append("td").html(`<span class="mut-badge" style="background:${color};">${escape_html(v.type)}</span>`);
    tr.append("td").attr("class", "mut-mono").html(
      `${escape_html(truncate_seq(v.ref))} &rarr; ${escape_html(truncate_seq(v.alt))}`
    );
    tr.append("td").style("font-weight", "600").text(`${(v.af * 100).toFixed(1)}%`);
    tr.append("td").attr("class", "mut-mono").text(
      `${v.alt_reads} / ${v.depth} (+${v.alt_fwd}/-${v.alt_rev})`
    );
    tr.append("td").text(v.gene || "-");
    tr.append("td").text(v.effect || "");

    const flagsHtml = [
      v.homopolymer ? `<span class="mut-flag">homopolymer</span>` : "",
      v.strand_bias ? `<span class="mut-flag">strand bias</span>` : ""
    ].join("");
    tr.append("td").html(flagsHtml);
  }
}

function apply_mutation_filters() {
  if (!current_browser) return;
  const filters = read_mutation_filters();
  current_filtered_variants = filter_variants(current_raw_variants, filters);

  if (current_variant_track && current_browser.tracks[current_variant_track.name]) {
    current_variant_track.set_variants(current_filtered_variants);
    current_variant_track.display_region();
  } else {
    current_variant_track = new variantTrack(
      current_browser,
      "Called Mutations",
      { track_h: 56 },
      current_filtered_variants
    );
    current_browser.add_track(current_variant_track);
  }

  render_mutation_table();
}

function run_mutation_calling() {
  if (!current_browser || current_filtered_alignments.length === 0) {
    show_error("Please align reads or load a SAM file before calling mutations.");
    return;
  }

  const t0 = performance.now();
  show_status(`Calling mutations across ${current_filtered_alignments.length.toLocaleString()} alignments...`);

  current_raw_variants = call_variants(
    current_filtered_alignments,
    current_browser.seqs,
    current_features
  );

  d3.select("#mutations_panel").style("display", "block");
  apply_mutation_filters();

  const elapsed = (performance.now() - t0).toFixed(0);
  show_status(
    `Called <strong>${current_filtered_variants.length.toLocaleString()}</strong> mutations in ${elapsed} ms. Click any row or lollipop to jump to that locus.`
  );
  setTimeout(hide_status, 4500);
}

function download_mutations_tsv() {
  if (!current_filtered_variants || current_filtered_variants.length === 0) {
    show_error("No filtered mutations to download.");
    return;
  }
  const tsv = variants_to_tsv(sort_variants(current_filtered_variants));
  const strain_name = current_browser?.config?.orgId || "mutations";
  const blob = new Blob([tsv], { type: "text/tab-separated-values" });
  const url = URL.createObjectURL(blob);
  const a = document.createElement("a");
  a.href = url;
  a.download = `${strain_name}_mutations.tsv`;
  document.body.appendChild(a);
  a.click();
  document.body.removeChild(a);
  URL.revokeObjectURL(url);
}

// =========================================================================
// Upload & Example Handlers
// =========================================================================

async function handle_reads_blob(blob, filename, jump_to_best = true) {
  if (!current_browser) {
    show_error("Please load a reference genome first");
    return;
  }
  const file_type = detect_file_type(filename);
  if (file_type !== "fasta" && file_type !== "fastq") {
    show_error("Unsupported reads file type. Please use FASTA or FASTQ (.fq, .fastq, .gz) files.");
    return;
  }

  try {
    const reference_fasta = get_reference_fasta();
    const preset_mode = d3.select("#preset_mode").node().value;
    const limit_reads = d3.select("#limit_reads_checkbox").node().checked;
    const read_limit = limit_reads ? parseInt(d3.select("#read_limit").node().value, 10) : null;
    const min_seq_length = parseInt(d3.select("#min_seq_length").node()?.value || 0, 10);

    const sam_output = await run_minimap2_alignment(
      reference_fasta,
      blob,
      filename,
      preset_mode,
      read_limit,
      min_seq_length
    );
    display_alignment_results(sam_output, jump_to_best);
  } catch (error) {
    console.error("Alignment error:", error);
    show_error("Alignment failed: " + error.message);
  }
}

function handle_genome_upload(file) {
  const filename = file.name;
  const file_type = detect_file_type(filename);
  if (file_type !== "genbank" && file_type !== "fasta") {
    show_error("Unsupported genome file type. Please use .gbk, .gbff, .gb, .fasta, or .fa.");
    return;
  }

  show_status(`Loading ${filename}...`);
  const reader = new FileReader();
  reader.onload = (event) => {
    try {
      const content = event.target.result;
      const strain = filename.replace(/\.[^.]+$/, "");
      if (file_type === "genbank") {
        const parsed = parse_genbank(content);
        build_browser(parsed, strain);
      } else {
        const seqs = parse_fasta(content);
        build_browser({ seqs, circular_contigs: Object.keys(seqs), features: [], aa_seqs: {} }, strain);
      }
      hide_status();
    } catch (error) {
      console.error("Error parsing genome file:", error);
      show_error("Error parsing genome file: " + error.message);
    }
  };
  reader.readAsText(file);
}

function handle_gff_upload(files) {
  if (!current_browser) {
    show_error("Please load a genome file first before adding GFF tracks.");
    return;
  }
  for (const file of files) {
    const reader = new FileReader();
    reader.onload = (event) => {
      try {
        const features = parse_gff(event.target.result, "CDS");
        current_features = current_features.concat(features);
        const track_name = file.name.replace(/\.[^.]+$/, "");
        const gff = new gffTrack(current_browser, track_name, { track_h: 45 }, features, "CDS");
        current_browser.add_track(gff);
      } catch (error) {
        show_error(`Error loading GFF ${file.name}: ${error.message}`);
      }
    };
    reader.readAsText(file);
  }
}

function handle_sam_upload(file) {
  if (!current_browser) {
    show_error("Please load a reference genome first before loading a SAM file.");
    return;
  }
  show_status(`Loading SAM file ${file.name}...`);
  const reader = new FileReader();
  reader.onload = (event) => {
    try {
      display_alignment_results(event.target.result, true);
    } catch (error) {
      show_error(`Error parsing SAM file: ${error.message}`);
    }
  };
  reader.readAsText(file);
}

function sync_af_controls(val) {
  const clamped = Math.max(0.05, Math.min(1, Number(val) || 0.15));
  d3.select("#mut_min_af").property("value", clamped.toFixed(2));
  d3.select("#mut_min_af_slider").property("value", clamped.toFixed(2));
  d3.selectAll(".mut-af-preset").each(function() {
    const preset = parseFloat(this.dataset.af);
    d3.select(this).classed("active", Math.abs(preset - clamped) < 0.005);
  });
}

function init_quick_align() {
  d3.select("#file_input").on("change", function() {
    if (this.files.length > 0) handle_genome_upload(this.files[0]);
  });

  d3.select("#gff_input").on("change", function() {
    if (this.files.length > 0) handle_gff_upload(this.files);
  });

  d3.select("#reads_input").on("change", async function() {
    if (this.files.length > 0) await handle_reads_blob(this.files[0], this.files[0].name, true);
  });

  d3.select("#sam_input").on("change", function() {
    if (this.files.length > 0) handle_sam_upload(this.files[0]);
  });

  d3.select("#download_sam_btn").on("click", download_alignment_results);
  d3.select("#call_mutations_btn").on("click", run_mutation_calling);
  d3.select("#download_tsv_btn").on("click", download_mutations_tsv);
  d3.select("#close_mutations_btn").on("click", () => {
    d3.select("#mutations_panel").style("display", "none");
  });

  const limit_checkbox = d3.select("#limit_reads_checkbox");
  const limit_input = d3.select("#read_limit");
  limit_checkbox.on("change", function() {
    limit_input.property("disabled", !this.checked);
  });

  // Live re-filtering when Min MAPQ or Min length changes
  d3.select("#min_mapq").on("change", () => apply_filters_and_render(false));
  d3.select("#min_seq_length").on("change", () => apply_filters_and_render(false));

  // Mutation filter controls
  d3.select("#mut_min_af_slider").on("input", function() {
    sync_af_controls(this.value);
    apply_mutation_filters();
  });
  d3.select("#mut_min_af").on("change", function() {
    sync_af_controls(this.value);
    apply_mutation_filters();
  });
  d3.selectAll(".mut-af-preset").on("click", function() {
    sync_af_controls(this.dataset.af);
    apply_mutation_filters();
  });
  d3.select("#mut_min_depth").on("change", apply_mutation_filters);
  d3.select("#mut_min_alt").on("change", apply_mutation_filters);
  d3.select("#mut_hide_homopolymer").on("change", apply_mutation_filters);
  d3.select("#mut_both_strands").on("change", apply_mutation_filters);
  d3.selectAll(".mut-type-cb").on("change", apply_mutation_filters);
  d3.select("#mut_search").on("input", apply_mutation_filters);

  // Table header sorting
  d3.selectAll("table.mut-table thead th[data-sort]").on("click", function() {
    const col = this.dataset.sort;
    if (mut_sort_col === col) {
      mut_sort_asc = !mut_sort_asc;
    } else {
      mut_sort_col = col;
      mut_sort_asc = col !== "af" && col !== "depth";
    }
    render_mutation_table();
  });
}

if (document.readyState === "loading") {
  document.addEventListener("DOMContentLoaded", init_quick_align);
} else {
  init_quick_align();
}
