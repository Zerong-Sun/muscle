import {
  buildRouteHash,
  clampProgress,
  filterRoutes,
  parseRouteHash,
  reconcileSelectedRouteId,
  summarizePortfolio,
} from "./route-model.js";

const VIEWS = [
  ["overview", "综述"],
  ["methods", "研发方式"],
  ["decisions", "决策记录"],
  ["evidence", "现有证据"],
  ["progress", "进展与风险"],
];

const STATUS_FILTERS = [
  ["all", "全部"],
  ["priority", "优先"],
  ["gated", "待门控"],
  ["later", "后续"],
];

const state = {
  routes: [],
  meta: null,
  selectedId: "03",
  view: "overview",
  filter: "all",
  query: "",
};

const $ = (selector) => document.querySelector(selector);

function node(tag, className, text) {
  const element = document.createElement(tag);
  if (className) element.className = className;
  if (text !== undefined) element.textContent = text;
  return element;
}

function append(parent, ...children) {
  for (const child of children.flat()) {
    if (child !== null && child !== undefined) parent.append(child);
  }
  return parent;
}

function link(label, href, className = "record-link") {
  const anchor = node("a", className, label);
  anchor.href = href;
  if (/^https?:/.test(href)) {
    anchor.target = "_blank";
    anchor.rel = "noreferrer";
  }
  return anchor;
}

function readHash() {
  const parsed = parseRouteHash(location.hash, { route: state.selectedId, view: state.view });
  state.selectedId = parsed.route;
  state.view = parsed.view;
}

function writeHash() {
  const next = buildRouteHash(state.selectedId, state.view);
  if (location.hash.slice(1) !== next) history.replaceState(null, "", `#${next}`);
}

function getSelectedRoute() {
  return state.routes.find((route) => route.id === state.selectedId) ?? state.routes[0];
}

function renderStats() {
  const summary = summarizePortfolio(state.routes);
  const stats = [
    [summary.routeCount, "条路线"],
    [summary.p0Count, "条 P0"],
    [summary.verifiedEvidenceCount, "项已验证证据"],
    [summary.openDecisionCount, "项待决策"],
  ];
  const container = $("#portfolio-stats");
  container.replaceChildren();
  for (const [value, label] of stats) {
    const item = node("div", "mini-stat");
    append(item, node("strong", "", String(value)), node("span", "", label));
    container.append(item);
  }
}

function renderFilters() {
  const container = $("#status-filters");
  container.replaceChildren();
  for (const [id, label] of STATUS_FILTERS) {
    const button = node("button", `filter-chip${state.filter === id ? " active" : ""}`, label);
    button.type = "button";
    button.setAttribute("aria-pressed", String(state.filter === id));
    button.addEventListener("click", () => {
      state.filter = id;
      renderFilters();
      renderRouteList();
    });
    container.append(button);
  }
}

function renderRouteList() {
  const container = $("#route-list");
  container.replaceChildren();
  const visible = filterRoutes(state.routes, state.filter, state.query);

  if (!visible.length) {
    const empty = node("p", "body-copy", "没有匹配的 Route。清空搜索或切换状态筛选。");
    empty.style.padding = "16px 12px";
    container.append(empty);
    return;
  }

  const reconciledId = reconcileSelectedRouteId(visible, state.selectedId);
  if (reconciledId !== state.selectedId) {
    state.selectedId = reconciledId;
    writeHash();
    renderRoute();
  }

  for (const route of visible) {
    const button = node(
      "button",
      `route-link${route.id === state.selectedId ? " active" : ""}`,
    );
    button.type = "button";
    button.setAttribute("aria-current", route.id === state.selectedId ? "page" : "false");
    const name = node("span", "route-name");
    append(name, node("strong", "", route.short_title), node("small", "", route.stage));
    append(
      button,
      node("span", "route-number", route.id),
      name,
      node("span", `status-dot ${route.status}`),
    );
    button.addEventListener("click", () => selectRoute(route.id));
    container.append(button);
  }
}

function selectRoute(routeId) {
  state.selectedId = routeId;
  writeHash();
  renderRouteList();
  renderRoute();
  if (matchMedia("(max-width: 760px)").matches) {
    $("#main-content").scrollIntoView({ behavior: "smooth", block: "start" });
  }
}

function renderHero(route) {
  const hero = $("#route-hero");
  hero.classList.remove("skeleton");
  hero.replaceChildren();

  const copy = node("div", "hero-copy");
  const kicker = node("div", "route-kicker");
  append(
    kicker,
    node("span", "route-code", `ROUTE ${route.id}`),
    node("span", `status-pill ${route.status}`, route.status_label),
    node("span", "status-pill", route.priority),
  );
  const meta = node("div", "hero-meta");
  for (const [label, value] of [
    ["阶段", route.stage],
    ["Owner", route.owner],
    ["更新时间", route.updated_at],
  ]) {
    const item = node("div", "meta-item");
    append(item, node("span", "", label), node("strong", "", value));
    meta.append(item);
  }
  append(copy, kicker, node("h2", "", route.title), node("p", "route-subtitle", route.one_liner), meta);

  const progress = node("div", "hero-progress");
  const progressTop = node("div", "progress-top");
  append(progressTop, node("span", "", "当前完成度"), node("strong", "", `${route.progress}%`));
  const track = node("div", "progress-track");
  track.setAttribute("role", "progressbar");
  track.setAttribute("aria-label", `Route ${route.id} 完成度`);
  track.setAttribute("aria-valuemin", "0");
  track.setAttribute("aria-valuemax", "100");
  track.setAttribute("aria-valuenow", String(clampProgress(route.progress)));
  const fill = node("div", "progress-fill");
  fill.style.width = `${clampProgress(route.progress)}%`;
  track.append(fill);
  const links = node("div", "hero-links");
  for (const reference of route.references.slice(0, 3)) {
    const anchor = link(reference.label, reference.url, "hero-link");
    anchor.append(node("span", "", "↗"));
    links.append(anchor);
  }
  append(progress, progressTop, track, links);
  append(hero, copy, progress);
}

function selectView(id) {
  state.view = id;
  writeHash();
  renderTabs();
  renderContent(getSelectedRoute());
  document.getElementById(`view-tab-${id}`).focus();
}

function renderTabs() {
  const container = $("#view-tabs");
  container.replaceChildren();
  for (const [index, [id, label]] of VIEWS.entries()) {
    const selected = state.view === id;
    const button = node("button", `view-tab${selected ? " active" : ""}`, label);
    button.type = "button";
    button.id = `view-tab-${id}`;
    button.tabIndex = selected ? 0 : -1;
    button.setAttribute("role", "tab");
    button.setAttribute("aria-selected", String(selected));
    button.setAttribute("aria-controls", "route-content");
    button.addEventListener("click", () => selectView(id));
    button.addEventListener("keydown", (event) => {
      let nextIndex;
      switch (event.key) {
        case "ArrowLeft": nextIndex = (index + VIEWS.length - 1) % VIEWS.length; break;
        case "ArrowRight": nextIndex = (index + 1) % VIEWS.length; break;
        case "Home": nextIndex = 0; break;
        case "End": nextIndex = VIEWS.length - 1; break;
        default: return;
      }
      event.preventDefault();
      selectView(VIEWS[nextIndex][0]);
    });
    container.append(button);
  }
}

function panel(title, options = {}) {
  const section = node("article", `panel${options.size ? ` ${options.size}` : ""}`);
  if (options.feature) section.classList.add("feature");
  const header = node("header", "panel-header");
  const heading = node("div");
  append(heading, node("h3", "", title), options.subtitle ? node("p", "", options.subtitle) : null);
  header.append(heading);
  section.append(header);
  return section;
}

function renderOverview(route) {
  const grid = node("div", "content-grid");
  route.review.forEach((section, index) => {
    const item = panel(section.heading, {
      size: index === 0 ? "half" : "half",
      feature: index === 0,
    });
    for (const paragraph of section.paragraphs) item.append(node("p", "body-copy", paragraph));
    grid.append(item);
  });

  const innovation = panel("核心创新", { subtitle: "必须通过对照实验而不是叙述证明" });
  const tags = node("ul", "tag-list");
  for (const item of route.innovations) tags.append(node("li", "tag", item));
  innovation.append(tags);
  grid.append(innovation);

  const metrics = panel("成功指标", { subtitle: "Route Gate 使用的预注册口径" });
  const metricList = node("div", "metric-list");
  for (const metric of route.metrics) {
    const card = node("div", "metric-card");
    append(
      card,
      node("span", "", metric.name),
      node("strong", "", metric.target),
      node("small", "", metric.gate),
    );
    metricList.append(card);
  }
  metrics.append(metricList);
  grid.append(metrics);
  return grid;
}

function renderMethods(route) {
  const grid = node("div", "content-grid");
  for (const method of route.methods) {
    const card = node("article", "record-card method-card");
    card.style.gridColumn = "span 12";
    append(card, node("span", "phase-number", String(method.phase).padStart(2, "0")));
    const top = node("div", "record-topline");
    append(top, node("span", "record-id", method.stage), node("span", "record-date", method.status));
    append(card, top, node("h4", "", method.name), node("p", "", method.purpose));
    const flow = node("div", "method-flow");
    const input = node("div", "method-box");
    append(input, node("span", "", "输入"), node("p", "", method.inputs));
    const output = node("div", "method-box");
    append(output, node("span", "", "输出 / DoD"), node("p", "", `${method.outputs}；${method.exit_criteria}`));
    append(flow, input, node("div", "flow-arrow", "→"), output);
    card.append(flow);
    grid.append(card);
  }
  return grid;
}

function renderDecisions(route) {
  const grid = node("div", "content-grid");
  const list = panel("决策日志", {
    subtitle: "已通过、暂定、开放和拒绝的决策都保留，不覆盖历史",
  });
  const records = node("div", "record-list");
  for (const decision of route.decisions) {
    const card = node("article", "record-card");
    const top = node("div", "record-topline");
    const left = node("div");
    append(left, node("span", "record-id", decision.id), node("span", `decision-status ${decision.status}`, decision.status));
    append(top, left, node("span", "record-date", decision.date));
    append(
      card,
      top,
      node("h4", "", decision.title),
      node("p", "", decision.decision),
      node("p", "", `依据：${decision.rationale}`),
      node("p", "", `Owner：${decision.owner}`),
    );
    records.append(card);
  }
  list.append(records);
  grid.append(list);
  return grid;
}

function renderEvidence(route) {
  const grid = node("div", "content-grid");
  const summary = panel("证据地图", {
    subtitle: "verified 表示可复核；partial 表示只支持部分主张；gap 表示尚无直接证据",
  });
  const records = node("div", "record-list");
  for (const evidence of route.evidence) {
    const card = node("article", "record-card");
    const top = node("div", "record-topline");
    const left = node("div");
    append(left, node("span", "record-id", evidence.id), node("span", `evidence-status ${evidence.status}`, evidence.status));
    append(top, left, node("span", "record-date", evidence.updated_at));
    append(
      card,
      top,
      node("h4", "", evidence.title),
      node("p", "", evidence.claim),
      node("p", "", `局限：${evidence.limitations}`),
    );
    if (evidence.source_url) card.append(link(evidence.source_label, evidence.source_url));
    records.append(card);
  }
  summary.append(records);
  grid.append(summary);
  return grid;
}

function renderProgress(route) {
  const grid = node("div", "content-grid");
  const milestones = panel("里程碑", { size: "half", subtitle: "Definition of Done 驱动的真实状态" });
  const timeline = node("div", "timeline");
  for (const item of route.milestones) {
    const row = node("div", "timeline-item");
    append(
      row,
      node("span", `timeline-marker ${item.status}`),
      node("h4", "", item.title),
      node("p", "", `${item.target_window} · ${item.definition_of_done}`),
      item.dependencies.length ? node("p", "", `依赖：${item.dependencies.join("、")}`) : null,
    );
    timeline.append(row);
  }
  milestones.append(timeline);

  const risks = panel("风险与缓解", { size: "half" });
  const riskList = node("div", "risk-list");
  for (const risk of route.risks) {
    const row = node("div", "risk-row");
    const copy = node("div");
    append(copy, node("h4", "", risk.title), node("p", "", risk.mitigation));
    append(row, node("span", `risk-level ${risk.level}`, risk.level), copy);
    riskList.append(row);
  }
  risks.append(riskList);

  const actions = panel("下一步", { subtitle: "每次更新至少关闭一项或明确 blocker" });
  const records = node("div", "record-list");
  for (const action of route.next_actions) {
    const card = node("article", "record-card");
    const top = node("div", "record-topline");
    append(top, node("span", "record-id", action.owner), node("span", "record-date", action.when));
    append(card, top, node("h4", "", action.title), node("p", "", `阻塞：${action.blocked_by || "无"}`));
    records.append(card);
  }
  actions.append(records);

  const updates = panel("进展日志", { subtitle: "按时间追加，不回写或覆盖已经发生的更新" });
  const updateTimeline = node("div", "timeline");
  for (const item of [...route.updates].sort((a, b) => b.date.localeCompare(a.date))) {
    const row = node("div", "timeline-item");
    append(
      row,
      node("span", "timeline-marker done"),
      node("h4", "", item.summary),
      node("p", "", `${item.date} · ${item.changes.join("；")}`),
      item.evidence_refs.length ? node("p", "", `证据：${item.evidence_refs.join("、")}`) : null,
    );
    updateTimeline.append(row);
  }
  updates.append(updateTimeline);
  append(grid, milestones, risks, updates, actions);
  return grid;
}

function renderContent(route) {
  const container = $("#route-content");
  container.classList.remove("skeleton");
  container.setAttribute("aria-labelledby", `view-tab-${state.view}`);
  const renderer = {
    overview: renderOverview,
    methods: renderMethods,
    decisions: renderDecisions,
    evidence: renderEvidence,
    progress: renderProgress,
  }[state.view];
  container.replaceChildren(renderer(route));
}

function renderRoute() {
  const route = getSelectedRoute();
  if (!route) return;
  renderHero(route);
  renderTabs();
  renderContent(route);
  document.title = `Route ${route.id} · ${route.short_title} · Muscle`;
}

function showError(error) {
  console.error(error);
  const template = $("#error-template");
  $("#route-hero").replaceChildren(template.content.cloneNode(true));
  $("#route-hero").classList.remove("skeleton");
  $("#route-content").replaceChildren();
  $("#data-version").textContent = "数据读取失败";
}

async function loadRoutes() {
  const response = await fetch("./data/routes/index.json", { cache: "no-store" });
  if (!response.ok) throw new Error(`Cannot load route index: ${response.status}`);
  const meta = await response.json();
  const routes = await Promise.all(
    meta.routes.map(async (entry) => {
      const routeResponse = await fetch(`./data/routes/${entry.file}`, { cache: "no-store" });
      if (!routeResponse.ok) throw new Error(`Cannot load ${entry.file}: ${routeResponse.status}`);
      return routeResponse.json();
    }),
  );
  state.meta = meta;
  state.routes = routes.sort((a, b) => Number(a.id) - Number(b.id));
}

function bindEvents() {
  $("#route-search").addEventListener("input", (event) => {
    state.query = event.target.value;
    renderRouteList();
  });
  window.addEventListener("hashchange", () => {
    readHash();
    renderRouteList();
    renderRoute();
  });
}

async function init() {
  try {
    readHash();
    await loadRoutes();
    if (!state.routes.some((route) => route.id === state.selectedId)) {
      state.selectedId = state.routes[0]?.id ?? "03";
    }
    writeHash();
    renderStats();
    renderFilters();
    renderRouteList();
    renderRoute();
    $("#data-version").textContent = `${state.meta.version} · 更新 ${state.meta.updated_at}`;
    bindEvents();
  } catch (error) {
    showError(error);
  }
}

init();
