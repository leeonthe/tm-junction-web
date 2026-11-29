import { useEffect, useState } from "react";
import type { Tab } from "../lib/route";

/**
 * Placeholder for a result tab while an in-place re-target (another transcript picked, the
 * transcript filter changed) is being analyzed. Grey blocks in the shape of the tab they
 * stand in for, so the page reads as "loading this" rather than frozen.
 *
 * `rows` is the gene's transcript count: the graph and the table keep the height they will
 * have again. `minHeight` is the height of the content being replaced, so the page does not
 * shrink under the reader's scroll position; the designer card takes up the slack, which
 * leaves the graph and the table at the bottom, about where the reader clicked.
 */
export default function ResultSkeleton({ tab, rows, minHeight, label }: {
  tab: Tab; rows: number; minHeight?: number; label: string;
}) {
  const n = Math.max(1, Math.min(rows, 12));
  return (
    <div className="sk-wrap" role="status" aria-busy="true" aria-label={label} style={{ minHeight }}>
      {tab === "summary" && (
        <>
          <div className="sk sk-banner" />
          <DesignerCard />
        </>
      )}
      {tab === "pan" && <DesignerCard />}
      {tab !== "pan" && (
        <div className="sk-tiles">
          {[0, 1, 2, 3].map((i) => <div key={i} className="sk sk-tile" />)}
        </div>
      )}
      <div className="sk-chips">
        {Array.from({ length: Math.min(n, 8) }, (_, i) => <div key={i} className="sk sk-chip" />)}
      </div>
      <section className="card">
        <div className="sk sk-title" />
        {Array.from({ length: n }, (_, i) => (
          <div key={i} className="sk-track">
            <div className="sk sk-track-label" />
            <div className="sk sk-track-bar" />
          </div>
        ))}
      </section>
      {tab !== "pan" && (
        <section className="card">
          <div className="sk sk-title" />
          {Array.from({ length: n }, (_, i) => <div key={i} className="sk sk-row sk-row-tall" />)}
        </section>
      )}
    </div>
  );
}

function DesignerCard() {
  return (
    <section className="card sk-grow">
      <div className="sk sk-title" />
      <div className="sk sk-line" style={{ width: "62%" }} />
      <div className="sk sk-line" style={{ width: "44%" }} />
      <div className="sk sk-block" />
      <div className="sk sk-row" />
      <div className="sk sk-row" />
      <div className="sk sk-row" />
    </section>
  );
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
