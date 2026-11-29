import { useEffect, useLayoutEffect, useRef, useState, type CSSProperties } from "react";
import type { Tab } from "../lib/route";

/**
 * Placeholder for a result tab while an in-place re-target (another transcript picked, the
 * transcript filter changed) is being analyzed, so the page reads as "loading this" rather
 * than frozen.
 *
 * Each part is drawn as the component it stands in for — the verdict banner with its icon
 * and three lines, the designer card with its pair rows and its settings rail, the stat
 * tiles, the filter chips, the exon tracks, the verdict table — inside that component's own
 * layout classes, so the pieces sit where the real ones will.
 *
 * `rows` is the gene's transcript count: the graph and the table keep the height they will
 * have again. `minHeight` is the height of the content being replaced, so the page does not
 * shrink under the reader's scroll position; the designer card adds or drops pair rows to
 * meet it, which leaves the graph and the table about where the reader clicked.
 */
export default function ResultSkeleton({ tab, rows, note, minHeight, label }: {
  tab: Tab; rows: number;
  /** The gene has a hard-case isoform, so the overview carries its note under the tiles. */
  note?: boolean;
  minHeight?: number; label: string;
}) {
  const n = Math.max(1, Math.min(rows, 12));
  const wrap = useRef<HTMLDivElement>(null);
  // How the designer is drawn: `pairs` rows, or — when the content being replaced had no
  // designer at all (a hard case shows a short note instead) — a card of that size.
  const [shape, setShape] = useState({ pairs: DEFAULT_PAIRS, compact: false });
  useLayoutEffect(() => {
    const w = wrap.current;
    const list = w?.querySelector<HTMLElement>(".pp-options");
    const foot = w?.querySelector<HTMLElement>(".pp-foot");
    if (!w || !list || !foot || !minHeight) return;
    const over = w.offsetHeight - minHeight;                                   // taller than what it replaces
    const spare = foot.offsetTop - (list.offsetTop + list.offsetHeight) - 14;  // room left inside the card
    if (over > 3 * PAIR_PITCH) setShape({ pairs: DEFAULT_PAIRS, compact: true });
    else if (over > 1) setShape({ pairs: Math.max(MIN_PAIRS, DEFAULT_PAIRS - Math.ceil(over / PAIR_PITCH)), compact: false });
    else if (spare >= PAIR_PITCH) setShape({ pairs: Math.min(MAX_PAIRS, DEFAULT_PAIRS + Math.floor(spare / PAIR_PITCH)), compact: false });
  }, [minHeight]);

  const designer = shape.compact ? <NoteCard /> : <DesignerRow pairs={shape.pairs} />;
  return (
    <div ref={wrap} className="sk-wrap" role="status" aria-busy="true" aria-label={label} style={{ minHeight }}>
      {tab === "summary" && (
        <>
          <section className="verdict sk-verdict">
            <B w={44} h={44} r={12} />
            <div className="v-body">
              <B w={300} h={24} r={99} />
              <B w={400} h={26} />
              <B w={280} h={14} />
            </div>
          </section>
          {designer}
        </>
      )}
      {tab === "pan" && designer}
      {tab !== "pan" && (
        <div className="stat-row">
          {[0, 1, 2, 3].map((i) => (
            <div key={i} className="stat-tile sk-stat">
              <B w={30} h={30} />
              <B w={120} h={12} />
            </div>
          ))}
        </div>
      )}
      {tab !== "pan" && note && (
        <section className="hardcase sk-hardcase">
          <B w={34} h={34} r={9} />
          <div className="sk-col"><B w={300} h={15} /><B w={520} h={12} /><B w={120} h={12} /></div>
        </section>
      )}
      <section className="tf">
        <div className="tf-head sk-tf-head"><B w={186} h={13} /><B w={90} h={12} /></div>
        <B w="48%" h={12} className="sk-tf-sub" />
        <div className="tf-row">
          {Array.from({ length: n }, (_, i) => <B key={i} w={i % 3 === 1 ? 198 : 180} h={28} r={99} />)}
        </div>
      </section>
      <section className="card">
        <div className="card-head sk-graph-head">
          <div className="sk-col"><B w={300} h={18} /><B w={190} h={12} /></div>
          <div className="sk-legend"><B w={104} h={12} /><B w={96} h={12} /><B w={74} h={12} /></div>
        </div>
        <div className="sk-tracks">
          {Array.from({ length: n }, (_, i) => (
            <div key={i} className="sk-track">
              <B w={i % 2 ? 118 : 104} h={13} />
              <div className="sk-exons">
                {exonsFor(i).map(([left, width]) => (
                  <span key={left} className="sk" style={{ left: `${left}%`, width: `${width}%` }} />
                ))}
              </div>
            </div>
          ))}
        </div>
        <div className="sk-axis" />
        <div className="sk-legend sk-graph-foot"><B w={126} h={11} /><B w={150} h={11} /><B w={120} h={11} /></div>
      </section>
      {tab !== "pan" && (
        <section className="card">
          <div className="card-head">
            <B w={170} h={18} />
            <B w={340} h={12} />
          </div>
          <div className="sk-tr sk-th"><B w={62} h={10} /><B w={30} h={10} /><B w={70} h={10} /><B w={88} h={10} /></div>
          {Array.from({ length: n }, (_, i) => (
            <div key={i} className="sk-tr">
              <div className="sk-col"><B w={128} h={14} /><B w={100} h={10} /></div>
              <B w={i % 2 ? 104 : 128} h={22} r={99} />
              <B w={i % 3 ? 150 : 210} h={13} />
              <B w={i % 2 ? 124 : 18} h={13} />
            </div>
          ))}
        </section>
      )}
    </div>
  );
}

const DEFAULT_PAIRS = 5, MIN_PAIRS = 3, MAX_PAIRS = 14;
/** One pair row plus the gap under it, in px (see .sk-opt / .pp-options). */
const PAIR_PITCH = 78;

/** One grey block. A width in px is a cap, not a demand: it narrows with its container. */
function B({ w, h, r, className }: { w: number | string; h: number; r?: number; className?: string }) {
  const style: CSSProperties = { width: w, height: h, borderRadius: r };
  return <span className={className ? `sk ${className}` : "sk"} style={style} />;
}

/** The designer card with its list of primer pairs, and the search-settings rail beside it. */
function DesignerRow({ pairs }: { pairs: number }) {
  return (
    <div className="jd-row sk-grow">
      <section className="card elevated jd sk-jd">
        <div className="jd-head">
          <div className="jd-head-main">
            <div className="jd-head-label"><B w={124} h={14} /><B w={58} h={22} r={99} /></div>
            <B w="62%" h={13} />
          </div>
        </div>
        <div className="pp-options">
          {Array.from({ length: pairs }, (_, i) => (
            <div key={i} className="pp-opt sk-opt">
              <B w={52} h={22} r={99} />
              <B w={i % 2 ? "50%" : "46%"} h={14} />
              <B w={i % 3 === 2 ? "88%" : "78%"} h={12} />
            </div>
          ))}
        </div>
        <div className="pp-foot">
          <div className="sk-col"><B w={250} h={14} /><B w={250} h={14} /></div>
          <div className="sk-btns"><B w={127} h={36} r={99} /><B w={120} h={36} r={99} /></div>
        </div>
      </section>
      <aside className="jd-rail">
        <div className="jd-rail-in sk-rail">
          <B w={96} h={11} />
          <Field span />
          <B w={64} h={11} className="sk-rail-sub" />
          <Field span />
          <Field />
          <B w={120} h={11} className="sk-rail-sub" />
          <div className="jd-rail-cond"><Field /><Field /><Field /><Field /></div>
          <B w={56} h={26} r={99} className="sk-rail-sub" />
        </div>
      </aside>
    </div>
  );
}

/** A labelled input of the settings rail: full width, or half of it. */
function Field({ span }: { span?: boolean }) {
  return (
    <div className="sk-field" style={span ? undefined : { width: "47%" }}>
      <B w={span ? 70 : 60} h={10} />
      <B w="100%" h={33} r={8} />
    </div>
  );
}

/** What a hard-case target shows in the designer's place: a short note. */
function NoteCard() {
  return (
    <section className="card sk-note">
      <B w={220} h={18} />
      <B w="64%" h={13} />
      <B w="42%" h={13} />
    </section>
  );
}

/** Exon blocks of one track as [left %, width %]: a 5′ end that varies, a shared 3′ run. */
function exonsFor(i: number): [number, number][] {
  const five: [number, number][] = i % 3 === 0 ? [[0, 3.6], [7.8, 1.3]] : i % 3 === 1 ? [[0, 1.3], [7.8, 1.3]] : [[0, 8.6]];
  return [...five, [51.5, 2.4], [56.5, 2.8], [62.6, 2.4], [67.4, 2.8], [72.8, 2], [79.8, 10.6], [93, 7]];
}

/**
 * `on`, but only once it has stayed on for `ms`. A re-target answered from the engine's
 * cache comes back in tens of milliseconds; swapping the page for a skeleton and back
 * within that would be a flash, not feedback.
 */
export function useDelayed(on: boolean, ms: number): boolean {
  const [shown, setShown] = useState(false);
  useEffect(() => {
    if (!on) { setShown(false); return; }
    const t = setTimeout(() => setShown(true), ms);
    return () => clearTimeout(t);
  }, [on, ms]);
  return on && shown;
}
