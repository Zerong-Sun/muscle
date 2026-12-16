export const ROUTE_VIEWS = ["overview", "methods", "decisions", "evidence", "progress"];
export const ROUTE_IDS = ["03", "04", "05", "06", "07", "08", "09", "10"];

const FILTER_BUCKETS = {
  all: null,
  priority: new Set(["priority", "active"]),
  gated: new Set(["gated", "preparation"]),
  later: new Set(["deferred", "research", "independent-poc"]),
};

const array = (value) => (Array.isArray(value) ? value : []);
const text = (value) => (typeof value === "string" ? value : "");

export function parseRouteHash(hash, defaults = { route: "03", view: "overview" }) {
  const params = new URLSearchParams(text(hash).replace(/^#/, ""));
  const route = params.get("route");
  const view = params.get("view");
  return {
    route: ROUTE_IDS.includes(route) ? route : defaults.route,
    view: ROUTE_VIEWS.includes(view) ? view : defaults.view,
  };
}

export function buildRouteHash(route, view) {
  const safeRoute = ROUTE_IDS.includes(route) ? route : "03";
  const safeView = ROUTE_VIEWS.includes(view) ? view : "overview";
  return `route=${safeRoute}&view=${safeView}`;
}

export function matchesRouteFilter(route, filter) {
  const bucket = FILTER_BUCKETS[filter] ?? FILTER_BUCKETS.all;
  return bucket === null || bucket.has(route?.status);
}

export function routeSearchText(route) {
  const values = [
    route?.id,
    route?.title,
    route?.short_title,
    route?.subtitle,
    route?.stage,
    route?.one_liner,
    ...array(route?.innovations),
    ...array(route?.review).flatMap((item) => [item?.heading, ...array(item?.paragraphs)]),
    ...array(route?.methods).flatMap((item) => [item?.name, item?.purpose, item?.inputs, item?.outputs]),
    ...array(route?.decisions).flatMap((item) => [item?.title, item?.decision, item?.rationale]),
    ...array(route?.evidence).flatMap((item) => [item?.title, item?.claim, item?.source_label]),
    ...array(route?.updates).flatMap((item) => [item?.summary, ...array(item?.changes)]),
    ...array(route?.milestones).flatMap((item) => [item?.title, item?.definition_of_done]),
    ...array(route?.next_actions).flatMap((item) => [item?.title, item?.owner, item?.blocked_by]),
  ];
  return values.map(text).join(" ").toLowerCase();
}

export function filterRoutes(routes, filter, query = "") {
  const normalizedQuery = text(query).trim().toLowerCase();
  return array(routes).filter(
    (route) =>
      matchesRouteFilter(route, filter) &&
      (!normalizedQuery || routeSearchText(route).includes(normalizedQuery)),
  );
}

export function reconcileSelectedRouteId(visibleRoutes, currentId) {
  const safeRoutes = array(visibleRoutes);
  if (safeRoutes.some((route) => route?.id === currentId)) return currentId;
  return safeRoutes[0]?.id ?? currentId;
}

export function summarizePortfolio(routes) {
  const safeRoutes = array(routes);
  const evidence = safeRoutes.flatMap((route) => array(route?.evidence));
  const decisions = safeRoutes.flatMap((route) => array(route?.decisions));
  return {
    routeCount: safeRoutes.length,
    p0Count: safeRoutes.filter((route) => route?.priority === "P0").length,
    verifiedEvidenceCount: evidence.filter((item) => item?.status === "verified").length,
    openDecisionCount: decisions.filter((item) => ["open", "provisional"].includes(item?.status)).length,
  };
}

export function clampProgress(value) {
  const numeric = Number(value);
  if (!Number.isFinite(numeric)) return 0;
  return Math.min(100, Math.max(0, numeric));
}
