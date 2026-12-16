import assert from "node:assert/strict";
import test from "node:test";

import {
  buildRouteHash,
  clampProgress,
  filterRoutes,
  matchesRouteFilter,
  parseRouteHash,
  routeSearchText,
  reconcileSelectedRouteId,
  summarizePortfolio,
} from "../route-model.js";

test("route hash accepts 03–10 and rejects invalid route/view", () => {
  assert.deepEqual(parseRouteHash("#route=10&view=evidence"), { route: "10", view: "evidence" });
  assert.deepEqual(parseRouteHash("#route=02&view=unknown"), { route: "03", view: "overview" });
  assert.equal(buildRouteHash("08", "progress"), "route=08&view=progress");
  assert.equal(buildRouteHash("99", "bad"), "route=03&view=overview");
});

test("status filters preserve the intended portfolio buckets", () => {
  assert.equal(matchesRouteFilter({ status: "priority" }, "priority"), true);
  assert.equal(matchesRouteFilter({ status: "preparation" }, "gated"), true);
  assert.equal(matchesRouteFilter({ status: "independent-poc" }, "later"), true);
  assert.equal(matchesRouteFilter({ status: "gated" }, "priority"), false);
  assert.equal(matchesRouteFilter({ status: "anything" }, "unknown"), true);
});

test("search index covers methods, decisions, evidence and progress", () => {
  const indexed = routeSearchText({
    id: "04",
    title: "Process value",
    innovations: ["branch"],
    review: [{ heading: "原理", paragraphs: ["counterfactual"] }],
    methods: [{ name: "trajectory replay", purpose: "迁移", inputs: "anchors", outputs: "policy" }],
    decisions: [{ title: "held-out", decision: "RFD3", rationale: "transfer" }],
    evidence: [{ title: "smoke", claim: "lineage", source_label: "report" }],
    milestones: [{ title: "Gate", definition_of_done: "AUC" }],
    updates: [{ summary: "进展", changes: ["adapter ready"] }],
    next_actions: [{ title: "freeze", owner: "Eval", blocked_by: "GPU" }],
  });
  for (const token of ["trajectory replay", "rfd3", "lineage", "auc", "gpu", "counterfactual", "adapter ready"]) {
    assert.ok(indexed.includes(token));
  }
});

test("combined search/filter and hidden selection reconciliation are deterministic", () => {
  const routes = [
    { id: "04", status: "priority", title: "process value" },
    { id: "07", status: "priority", title: "geometric search" },
    { id: "09", status: "research", title: "world model" },
  ];
  assert.deepEqual(filterRoutes(routes, "priority", "search").map((route) => route.id), ["07"]);
  assert.equal(reconcileSelectedRouteId([routes[1]], "04"), "07");
  assert.equal(reconcileSelectedRouteId([routes[1]], "07"), "07");
  assert.equal(reconcileSelectedRouteId([], "04"), "04");
});

test("search index tolerates incomplete records", () => {
  assert.equal(routeSearchText({ id: "03" }).trim(), "03");
  assert.equal(routeSearchText(null).trim(), "");
});

test("portfolio summary counts only verified evidence and open decisions", () => {
  assert.deepEqual(
    summarizePortfolio([
      {
        priority: "P0",
        evidence: [{ status: "verified" }, { status: "partial" }],
        decisions: [{ status: "open" }, { status: "accepted" }],
      },
      {
        priority: "P1",
        evidence: [{ status: "verified" }],
        decisions: [{ status: "provisional" }],
      },
    ]),
    { routeCount: 2, p0Count: 1, verifiedEvidenceCount: 2, openDecisionCount: 2 },
  );
  assert.deepEqual(summarizePortfolio(null), {
    routeCount: 0,
    p0Count: 0,
    verifiedEvidenceCount: 0,
    openDecisionCount: 0,
  });
});

test("progress values are clamped for defensive rendering", () => {
  assert.equal(clampProgress(-5), 0);
  assert.equal(clampProgress(42), 42);
  assert.equal(clampProgress(120), 100);
  assert.equal(clampProgress("bad"), 0);
});
