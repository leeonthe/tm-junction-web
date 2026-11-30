import { useMemo, useState } from "react";
import { ArrowRight } from "./icons";
import { JunctionWorkbench, useJunctionSettings, type JunctionGeom } from "./JunctionWorkbench";
import { BracketGlyph, TargetGlyph, buildCells } from "./GraphCard";

/**
 * The drag demo's junction is real: GAPDH NM_001357943.2, exon 3 | exon 4 — the junction
 * the designer itself recommends for that transcript — 48 nt each side, taken from the
 * seeded RefSeq sequence. A made-up sequence would behave differently from anything the
 * user later meets; this one behaves exactly like the page they are being taught. This
 * junction replaced the earlier exon 1 | 2 one, whose GC cliff auto-picked a primer with
 * uncomfortably short arms: here the pick is a textbook 22-mer with 12 / 10 nt arms.
 */
const DEMO_ARM5 = "GTGGATATTGTTGCCATCAATGACCCCTTCATTGACCTCAACTACATG";
const DEMO_ARM3 = "GCTGAGAACGGGAAGCTTGTCATCAATGGAAATCCCATCACCATCTTC";

/** The junction designer, live, exactly as it runs after a real analysis. */
function DragDemo() {
  const s = useJunctionSettings();
  const geom = useMemo((): JunctionGeom => {
    const seq = DEMO_ARM5 + DEMO_ARM3;
    const jx = DEMO_ARM5.length;
    return {
      seq, jx, leftBound: 0, rightBound: seq.length, winStart: 0, winEnd: seq.length,
      classOf: (i) => (i < jx ? "ex-a" : "ex-b"),
      leftLabel: "5′ arm", rightLabel: "3′ arm",
    };
  }, []);
  return <JunctionWorkbench geom={geom} s={s} reseedKey="guide-demo" />;
}

/**
 * One primer-design strategy, drawn the way the exon graph draws it: tier-coloured exons,
 * yellow primer target sites, a red bracket for a single EEJ, magenta for a double. The
 * five figures below are the full vocabulary of the graph's annotations — a reader who can
 * parse these five can parse any transcript the tool shows them.
 */
function StrategyFig({ yellows = [], brackets = [], tier = "--eej" }: {
  yellows?: number[];
  brackets?: { from: number; to: number; combo?: boolean }[];
  tier?: string;
}) {
  const X = [12, 92, 172, 252, 332, 412];      // 6 exons, fixed layout
  const W = [56, 36, 42, 36, 42, 66];
  const mid = (i: number) => X[i] + W[i] / 2;
  return (
    <svg className="strat-fig" viewBox="0 0 490 46" aria-hidden="true">
      <line x1={8} y1={30} x2={484} y2={30} stroke="var(--border-2)" strokeWidth={1.5} />
      {X.map((x, i) => (
        <rect key={i} x={x} y={22} width={W[i]} height={16} rx={3}
          fill={yellows.includes(i) ? "var(--amp-pair)" : `var(${tier})`} />
      ))}
      {brackets.map((b, k) => (
        <path key={k}
          d={`M${mid(b.from)} 18 L${mid(b.from)} 9 L${mid(b.to)} 9 L${mid(b.to)} 18`}
          fill="none" stroke={b.combo ? "var(--eej-combo)" : "var(--eej-single)"}
          strokeWidth={2.5} strokeLinecap="round" strokeLinejoin="round" />
      ))}
    </svg>
  );
}

/** The five annotations, in the order of how much the design asks of the transcript. */
const STRATEGIES: { name: string; fig: React.ReactNode; what: string }[] = [
  {
    name: "Single primer target site",
    fig: <StrategyFig tier="--conv" yellows={[2]} />,
    what: "One exon region (yellow) is unique to this transcript. Either primer of an "
      + "ordinary pair covers it; the other sits wherever the amplicon needs.",
  },
  {
    name: "Double primer target site",
    fig: <StrategyFig tier="--conv" yellows={[1, 4]} />,
    what: "No single exon is unique, but this combination of two exons is — no sibling "
      + "carries both. Forward goes in one, reverse in the other, and only this "
      + "transcript can form the product.",
  },
  {
    name: "Single EEJ",
    fig: <StrategyFig brackets={[{ from: 2, to: 3 }]} />,
    what: "One exon–exon junction (red bracket) is unique. A primer spanning it — the "
      + "junction designer's job — fires only on this transcript; its partner is an "
      + "ordinary primer nearby.",
  },
  {
    name: "Single EEJ + primer target site",
    fig: <StrategyFig brackets={[{ from: 1, to: 2 }]} yellows={[4]} />,
    what: "Neither the junction nor the exon region is unique alone, but no sibling has "
      + "both. The EEJ primer spans the bracket and its partner must sit in the yellow "
      + "region — the pair is the specificity.",
  },
  {
    name: "Double EEJ",
    fig: <StrategyFig brackets={[{ from: 0, to: 1, combo: true }, { from: 3, to: 4, combo: true }]} />,
    what: "Only a combination of two junctions (magenta brackets) isolates this "
      + "transcript. Both primers must be junction-spanning — one across each.",
  },
];

/** The graph key's colour picker, live: pick a colour, the mini track follows. */
const DEMO_TOKENS = [
  { token: "--eej-single", label: "Single EEJ primer", glyph: <BracketGlyph /> },
  { token: "--eej-combo", label: "Double EEJ primer pair", glyph: <BracketGlyph combo /> },
  { token: "--amp-pair", label: "Primer target site", glyph: <TargetGlyph /> },
];

function ColorDemo() {
  const [overrides, setOverrides] = useState<Record<string, string>>({});
  const [open, setOpen] = useState<string | null>(null);
  const [defaults, setDefaults] = useState<Record<string, string>>({});

  const openFor = (token: string) => {
    setDefaults(() => {
      const cs = getComputedStyle(document.documentElement);
      const out: Record<string, string> = {};
      for (const { token: k } of DEMO_TOKENS) out[k] = cs.getPropertyValue(k).trim().toUpperCase();
      return out;
    });
    setOpen((o) => (o === token ? null : token));
  };
  const effective = { ...defaults, ...Object.fromEntries(
    Object.entries(overrides).map(([k, v]) => [k, v.toUpperCase()])) };

  return (
    <div className="guide-colordemo" style={overrides as React.CSSProperties}>
      {/* A miniature of the exon graph, drawn with the same tokens the picker changes —
          the point of the demo is watching the mark follow the choice. */}
      <svg width="100%" height="56" viewBox="0 0 560 56" aria-label="Colour demo track">
        <line x1={10} y1={34} x2={550} y2={34} stroke="var(--border-2)" strokeWidth={1.5} />
        {[[10, 60], [110, 40], [190, 46], [300, 40], [380, 56], [480, 70]].map(([x, w], i) => (
          <rect key={i} x={x} y={26} width={w} height={16} rx={3}
            fill={i === 2 ? "var(--amp-pair)" : "var(--eej)"} />
        ))}
        <path d="M72 22 L72 12 L108 12 L108 22" fill="none" stroke="var(--eej-single)"
          strokeWidth={2.5} strokeLinecap="round" strokeLinejoin="round" />
        <path d="M342 22 L342 12 L378 12 L378 22" fill="none" stroke="var(--eej-combo)"
          strokeWidth={2.5} strokeLinecap="round" strokeLinejoin="round" />
      </svg>
      <p className="g-note" style={{ margin: "6px 0 0" }}>
        {DEMO_TOKENS.map(({ token, label, glyph }, i) => (
          <span key={token}>
            {i > 0 && <span className="g-sep">·</span>}
            <span className="g-key">
              <button type="button" className="g-key-btn" aria-expanded={open === token}
                aria-label={`Change ${label} color`} onClick={() => openFor(token)}>
                {glyph} {label}
              </button>
              {open === token && (
                <div className="sw-pop up" role="dialog" aria-label={`${label} color`}>
                  <div className="sw-grid">
                    {buildCells(defaults, effective).map((c) => (
                      <button type="button" key={c} aria-label={c}
                        className={`sw-cell${effective[token] === c ? " on" : ""}`}
                        style={{ background: c }}
                        onClick={() => { setOverrides((o) => ({ ...o, [token]: c })); setOpen(null); }} />
                    ))}
                  </div>
                </div>
              )}
            </span>
          </span>
        ))}
      </p>
    </div>
  );
}

/**
 * The how-to page. The Method page answers "why are these numbers right"; this one answers
 * "what do I click". Same layout shell (.mth) so the two read as siblings, but everything
 * here names things as they appear on screen, in the order a first analysis meets them.
 */
export default function Guide({ onBack, onMethod, backLabel }: {
  onBack: () => void; onMethod: () => void; backLabel: string;
}) {
  return (
    <div className="mth">
      <button type="button" className="mth-back" onClick={onBack}>
        <span className="rev"><ArrowRight /></span>{backLabel}
      </button>

      <header className="mth-head">
        <p className="card-label" style={{ margin: 0 }}>How to use</p>
        <h1>From a transcript to its primers</h1>
        <p className="mth-lede">
          The tool answers one question: can this transcript be amplified without also
          amplifying its sibling isoforms — and if so, with which primers. A full run takes
          under a minute.
        </p>
      </header>

      <section className="card mth-card">
        <p className="card-label">1 · Enter your target</p>
        <p>
          Pick the <b>species</b> in the search bar — human, mouse, rat, fruit fly,
          baker's yeast or zebrafish — and search by <b>gene symbol</b> (e.g. GAPDH, or
          Gapdh in mouse) to see every curated transcript of the gene — NM mRNAs and NR
          non-coding RNAs alike — drawn against the genome, then click the variant you want.
          If you already know the transcript, switch to <b>NCBI ID</b> and paste the RefSeq
          accession (NM or NR, e.g. NM_002046.7) — it goes straight to analysis, and needs no
          species: an accession belongs to exactly one organism, so the tool reads it off
          the record. <b>Custom sequence</b> skips
          NCBI entirely: paste your own transcripts, exon by exon, and the tool compares them
          and designs against them (§ 6).
        </p>
        <p className="mth-note">
          Capitalization is NCBI's to decide, not yours to remember: symbols are matched
          whatever the case and shown in their official spelling — GAPDH in human, Gapdh in
          mouse and rat, gapdh in zebrafish, TDH3 in yeast — and an alias (p53, Oct4) resolves
          to the gene's official symbol.
        </p>
        <p className="mth-note">
          Only curated RefSeq transcripts are used — NM (mRNA) and NR (non-coding RNA), not
          the XM/XR models — on the species' reference assembly (GRCh38, GRCm39, GRCr8, …),
          named on every result. A record NCBI has revised since its last annotation run can
          be listed without genomic coordinates; the tool says so rather than showing a gene
          with no transcripts. A non-coding gene with only NR transcripts, such as
          HTRA1-AS1, is searched the same way; and where a gene has both classes, its NR
          transcripts are compared alongside the NM ones, since a primer meets both in the
          same cDNA. If a gene lists fewer transcripts
          than you expect, look under the accessions: RefSeq IDs that share an identical
          sequence and exon structure are one transcript here, and the duplicates are named
          under the row that represents them.
        </p>
      </section>

      <section className="card mth-card">
        <p className="card-label">2 · Read the verdict</p>
        <p>Every isoform of the gene is compared against the others and lands in one of three tiers:</p>
        <ul className="mth-list">
          <li><b className="t-conv-ink">EEJ-independent</b> — part of an exon is unique to
            this transcript. An ordinary primer pair placed there is specific.</li>
          <li><b className="t-eej-ink">EEJ-dependent</b> — no exonic stretch is unique, but
            one exon–exon junction is. A primer spanning that junction is specific.</li>
          <li><b className="t-hard-ink">Infeasible</b> — no unique region or junction exists,
            and no combination of two is unique either. No primer pair can isolate it, not
            even two junction primers.</li>
        </ul>
        <p className="mth-note">
          The yellow marks on the exon graph are primer target sites — the regions that
          actually distinguish your transcript. Hover any exon or bracket for its details.
        </p>
        <p>
          Every colour on the graph can be changed — click a swatch in the legend, or an
          entry in the key under the graph. Try it here; the marks follow your choice:
        </p>
        <ColorDemo />
      </section>

      <section className="card mth-card">
        <p className="card-label">3 · The five design strategies</p>
        <p>
          The verdict decides <em>which kind</em> of design isolates your transcript, and the
          exon graph annotates it. These five marks are the whole vocabulary:
        </p>
        <div className="strat-list">
          {STRATEGIES.map((s) => (
            <div className="strat" key={s.name}>
              {s.fig}
              <p><b>{s.name}</b> — {s.what}</p>
            </div>
          ))}
        </div>
        <p className="mth-note">
          Yellow always means "a primer must cover this"; a bracket always means "a primer
          must span this junction". Red marks a single required junction, magenta a
          two-junction combination.
        </p>
      </section>

      <section className="card mth-card">
        <p className="card-label">4 · Take the primers</p>
        <p>
          For an <b>EEJ-independent</b> target, the <i>Primer pair options</i> card lists
          ready Tm-matched pairs. Adjust the amplicon window or Tm range if your assay needs
          it, pick a pair, and use <i>Copy pair</i>. <i>View on cDNA</i> shows exactly where
          each primer binds.
        </p>
        <p>
          For an <b>EEJ-dependent</b> target, the junction designer opens on a suggested
          primer (highlighted on the sequence). Drag across the sequence to move or resize
          it — every Tm below recalculates as you go. A primer is valid when its
          whole-primer Tm sits in your range while each arm alone stays at least
          15&nbsp;°C below it; that gap is what stops the primer firing on isoforms that
          carry only one side of the junction. The <i>Second primer</i> panel then finds a
          Tm-matched partner for a normal amplicon, and <i>Copy pair</i> gives both oligos.
        </p>
        <p>
          This one is live — GAPDH's exon&nbsp;3–exon&nbsp;4 junction (NM_001357943.2),
          the real designer.
          Drag across the letters and watch the verdict and the three Tm cards react;
          drag a window that sits all on one side and see <em>why</em> it fails:
        </p>
        <DragDemo />
        <p className="mth-note">
          Both the <b>Primer Tm</b> range and the <b>Reaction conditions</b> (Na⁺/K⁺, Mg²⁺,
          dNTPs, primer concentration) are yours to change, in every designer's settings
          panel — every Tm on the page recalculates from what you set. Match them to your
          own assay and master mix before trusting the numbers; Reset returns the defaults.
        </p>
      </section>

      <section className="card mth-card">
        <p className="card-label">5 · Gene-wide tools</p>
        <p>
          The <i>Gene classification</i> tab shows the whole gene: every isoform's exon
          structure, its tier, and its per-isoform verdict — click any row to design for
          that transcript instead. The <i>Multiple-transcript amplification</i> tab is the opposite job:
          one primer pair that amplifies as many of the gene's variants as possible at a
          single product size, for measuring total expression rather than one isoform.
        </p>
        <p>
          That tab is a designer like the others. Pick the two exons the primers sit in
          (<b>Target exons</b> in the settings panel — only exons in a run every transcript carries
          identically are offered, and the note beneath says how many carry the chosen two
          as one run), set the <b>product size</b>, Tm range and Tm
          match, and the pairs re-search live. Every pair names the transcripts it amplifies,
          checked from each one's mRNA: both primer sites present, once, and the product the
          same length — a transcript that gives another length is a second band and is listed
          as missed. <b>View on cDNA</b> shows the pair in place, and the exon graph below
          paints the co-amplified region — forward site to reverse site — in every transcript
          the pair covers, with the band each one gives at the end of its row.
        </p>
      </section>

      <section className="card mth-card">
        <p className="card-label">6 · Your own transcripts</p>
        <p>
          <b>Custom sequence</b> works with no RefSeq record at all. Each row is either a{" "}
          <b>custom</b> sequence — one you paste, newly found or taken from another database such
          as Ensembl — or an <b>existing</b> one: type a RefSeq gene symbol (every transcript of
          the gene) or an accession (that transcript), and the row checks it exists at NCBI and
          marks itself valid; its sequence is never shown, only compared. For a pasted sequence,
          type <span className="mono">|</span> at each exon boundary and the box relabels itself
          as <span className="mono">Exon 1:</span>, <span className="mono">Exon 2:</span> … as you
          go; or, if you know where the exons are, give their ends, their ranges or their
          lengths under the box (<i>89, 141, 241</i> — or <i>1-89, 90-141</i> — or <i>89, 52,
          100</i>), see the exons it makes, and press <b>Split</b> — nobody should have to count
          to 89. A paste with no boundaries is one exon — unless it is the target and there are
          transcripts to compare it with: then its exons are read off where those transcripts
          splice inside the sequence they share, and the page says which boundaries it inferred
          (a splice none of them shares cannot be, so type it yourself). Choose the <b>target</b>, tick the
          transcripts it must be told apart from — or, under <b>Shared amplification</b>, the
          ones it must be amplified together with — and press <b>Compare &amp; design</b>. With
          no other rows the design simply runs on the target: a pair anywhere on it, or a
          Tm-guided junction primer across a splice you pick. <b>Load example</b> fills the rows
          with every GAPDH transcript, so the result can be set beside the RefSeq flow's.
        </p>
        <p>
          The transcripts are compared by <b>sequence, never by exon number</b>: exon 2 of one
          variant may be exon 3 of another, or half of it. Every stretch the target shares with
          another transcript is found, the stretches are put in order, and your boundaries are
          laid over them — the block map then draws every transcript on one axis of columns,
          one column per stretch, the same label in the same place being the same sequence,
          so a skipped exon reads as a gap and an alternative exon as a hatched column only its
          row fills; a red boundary marks a junction of the target nobody else has. Below it
          each exon of each transcript is described in those terms (identical to a target exon,
          within it, spanning two of them, not in the target), and a note says when a repeat
          makes the correspondence ambiguous. The verdict, the designers and the primer QC are
          then the same as for a RefSeq transcript, and the input check lists anything wrong
          with the paste — an ambiguous base, an empty exon, a duplicated one — before design.
        </p>
        <p>
          Whatever pair is on screen is checked against <b>every transcript you supplied</b>,
          ticked or not: which give a product, of what size, and whether it is the same product
          as the target's. A transcript that gives the identical amplicon is named as
          co-amplified rather than the pair being called non-specific; one that gives another
          size is a second band. Each primer's closest match elsewhere is shown with its
          mismatches, the 3′ ones separately, since a site missed by one base may still prime.
          And when no single pair can isolate the target, the page says why — which junction or
          exon every candidate shares with which transcript, and which transcripts any pair
          would necessarily amplify — so that "no unique primer" reads as a fact about the
          transcripts, not as a failure of the search.
        </p>
      </section>

      <section className="card mth-card">
        <p className="card-label">7 · Before you order</p>
        <p>
          Every amplicon here spans at least two exons, so a product off contaminating
          genomic DNA either fails or runs visibly longer on a gel. The one exception is a{" "}
          <b>single-exon transcript</b> — intronless genes are the rule in yeast and not rare
          elsewhere (human JUN, the histones). It has no junction to span, so its pair sits
          inside its one exon, and a gene that has such a transcript gets whole-transcript
          pairs in the stretch its transcripts share, since no product across a junction can
          include it. Those pairs are marked: genomic DNA gives the same band, so DNase-treat
          the RNA and run a no-RT control alongside. And the transcript set itself is yours to
          edit: the chips above the tabs list every transcript of the gene, and clicking one
          sets it aside — every verdict and pair is then made as if the gene did not have it,
          so you can amplify only the transcripts you want, or measure the gene without a
          variant you do not expect in the sample. Specificity is
          established within the gene's RefSeq (NM + NR) isoform set — for genome-wide uniqueness, run
          the pair through NCBI Primer-BLAST or UCSC's BLAT (Genome Browser → Tools →
          Blat) as usual. The formulas and constants behind every
          number are on the{" "}
          <button type="button" className="linkish" onClick={onMethod}>Method</button> page.
        </p>
      </section>

      <button type="button" className="mth-back bottom" onClick={onBack}>
        <span className="rev"><ArrowRight /></span>{backLabel}
      </button>
    </div>
  );
}
