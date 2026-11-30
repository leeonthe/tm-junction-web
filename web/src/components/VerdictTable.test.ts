import { describe, expect, it } from "vitest";
import { eejPlan, mechanism } from "./VerdictTable";
import type { TranscriptVerdict } from "../lib/types";

/**
 * The per-isoform table has to say what a transcript COSTS, not merely that it needs a
 * junction. "Junction-spanning primer" covered three different designs — one primer, two
 * primers, or one plus a conventional partner — which is the distinction a reader scanning
 * this table is actually looking for.
 *
 * Both columns read one classifier, so a row cannot advertise one design in Mechanism and a
 * different one in EEJ location. Shapes below are the real TCF7L2 / OPA1 verdicts.
 */

const v = (over: Partial<TranscriptVerdict>): TranscriptVerdict => ({
  accession: "NM_x", is_mane: false, tier: "NEEDS_EEJ", amplifiable: true, needs_eej: true,
  unique_regions: [], unique_junctions: [], recommended_junction: null,
  structurally_contained: true, exons: [], amplify_exon_pair: null, combo_junctions: null,
  ...over,
} as TranscriptVerdict);

const jx = (d: number, a: number) => ({ donor_order: d, acceptor_order: a, label: `exon ${d}–exon ${a}` });

describe("eejPlan", () => {
  it("one unique junction → one primer, that junction", () => {
    // TCF7L2 NM_001146285.2: recommended exon 11–12, no combo exon.
    const p = eejPlan(v({ recommended_junction: jx(11, 12) }))!;
    expect(p.kind).toBe("one");
    expect(p.junctions).toEqual(["exon 11–exon 12"]);
  });

  it("two junctions → two primers, both junctions", () => {
    // TCF7L2 NM_001146284.2: combo_junctions [[6,7],[12,13]], no recommended junction.
    const p = eejPlan(v({ combo_junctions: [[6, 7], [12, 13]] }))!;
    expect(p.kind).toBe("two");
    expect(p.junctions).toEqual(["exon 6–exon 7", "exon 12–exon 13"]);
  });

  it("junction + one distinguishing exon → the combination, and BOTH its halves", () => {
    // TCF7L2 NM_001198527.2: recommended exon 6–7 plus exon 14. The pair is only specific
    // together, so the location column has to name the exon as well as the junction.
    const p = eejPlan(v({ recommended_junction: jx(6, 7), amplify_exon_pair: [14] }))!;
    expect(p.kind).toBe("combo");
    expect(p.junctions).toEqual(["exon 6–exon 7"]);
    expect(p.exon).toBe(14);
  });

  it("carries no exon for designs that are junctions only", () => {
    expect(eejPlan(v({ recommended_junction: jx(11, 12) }))!.exon).toBeUndefined();
    expect(eejPlan(v({ combo_junctions: [[6, 7], [12, 13]] }))!.exon).toBeUndefined();
  });

  it("does not mistake a 7c conventional exon PAIR for a junction+exon combo", () => {
    // NM_001367943.1 carries amplify_exon_pair [4, 14] — two exons and no junction. The
    // length-1 test is what keeps it out of the combo branch; tier alone would too, but
    // both guards matter if a future tier ever carries a pair.
    const t = v({ tier: "CONVENTIONAL", amplify_exon_pair: [4, 14], needs_eej: false });
    expect(eejPlan(t)).toBeNull();
    expect(mechanism(t)).toBe("Exon pair · exon 4 + exon 14");
  });

  it("is null wherever there is no EEJ design to name", () => {
    expect(eejPlan(v({ tier: "NO_SINGLE_UNIQUE_JUNCTION", needs_eej: false }))).toBeNull();
    expect(eejPlan(v({ tier: "CONVENTIONAL", needs_eej: false }))).toBeNull();
  });
});

describe("mechanism", () => {
  it("names the primer count for each EEJ design", () => {
    expect(mechanism(v({ recommended_junction: jx(11, 12) }))).toBe("One EEJ primer");
    expect(mechanism(v({ combo_junctions: [[6, 7], [12, 13]] }))).toBe("Two EEJ primers");
    expect(mechanism(v({ recommended_junction: jx(6, 7), amplify_exon_pair: [14] })))
      .toBe("EEJ + exon combination");
  });

  it("leaves conventional rows alone", () => {
    expect(mechanism(v({
      tier: "CONVENTIONAL", needs_eej: false,
      unique_regions: [{ exon_order: 5, window_count: 122, side: "either", uniq_len: 141 }],
    }))).toBe("Unique region · exon 5 (141 nt)");
  });

  it("keeps the hard-case wording in Mechanism, where it belongs", () => {
    // The prose moved OUT of the EEJ-location column, not out of the table: that column
    // holds coordinates, and a hard case has none.
    const hard = v({ tier: "NO_SINGLE_UNIQUE_JUNCTION", amplifiable: false, needs_eej: false });
    expect(mechanism(hard)).toBe("No unique feature or combination");
    expect(eejPlan(hard)).toBeNull();
  });
});

/**
 * A gene with ONE NM transcript has nothing to be distinguished from, so the sequence scan
 * marks every exon "unique" and `unique_regions[0]` is just whichever sorted first — always
 * exon 1. Naming it stated a constraint that does not exist, and pointed the designer at
 * ACTB NM_001101.5's 78-nt GC-rich exon 1, which admits no pair under 65 °C.
 */
describe("sole-isoform transcripts", () => {
  const actbLike = v({
    tier: "CONVENTIONAL", needs_eej: false,
    unique_regions: [
      { exon_order: 1, window_count: 59, side: "forward", uniq_len: 78 },
      { exon_order: 6, window_count: 725, side: "reverse", uniq_len: 744 },
    ],
  });

  it("says the whole transcript is targetable instead of naming exon 1", () => {
    expect(mechanism(actbLike, true)).toBe("Any two nearby exons");
    expect(mechanism(actbLike, true)).not.toContain("exon 1");
  });

  it("does not name two exons on a transcript that has one", () => {
    // Yeast TDH3 NM_001181321.3: one transcript, ONE exon. Intronless genes are the rule in
    // yeast (and the exception in human — JUN), and "any two nearby exons" is advice that
    // cannot be followed there.
    const exon = { order: 1, begin: 882812, end: 883810, length: 999, tx_begin: 1, tx_end: 999,
                   cds: "cds" as const, gc: 47, unique_sites: 980 };
    const tdh3Like = v({ tier: "CONVENTIONAL", needs_eej: false, exons: [exon],
                         unique_regions: [{ exon_order: 1, window_count: 980, side: "either", uniq_len: 999 }] });
    expect(mechanism(tdh3Like, true)).toBe("Same-exon pair · single exon");
    // Two exons (yeast ACT1) is back to the ordinary sole-isoform wording.
    expect(mechanism({ ...tdh3Like, exons: [exon, { ...exon, order: 2 }] }, true)).toBe("Any two nearby exons");
  });

  it("leaves multi-isoform genes alone — there the exon IS the constraint", () => {
    expect(mechanism(actbLike, false)).toBe("Unique region · exon 1 (78 nt)");
  });

  it("does not relabel a sole isoform that still needs a junction", () => {
    // solo only removes a false constraint on CONVENTIONAL rows; it cannot make an EEJ
    // design unnecessary, so those keep their own wording.
    const eej = v({ recommended_junction: jx(3, 4) });
    expect(mechanism(eej, true)).toBe("One EEJ primer");
  });
});
