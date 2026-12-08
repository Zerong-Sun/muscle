import { readFile, readdir, stat } from "node:fs/promises";
import { dirname, resolve } from "node:path";
import { fileURLToPath } from "node:url";

const here = dirname(fileURLToPath(import.meta.url));
const dashboardRoot = resolve(here, "..");
const repoRoot = resolve(dashboardRoot, "..");
const routeDir = resolve(dashboardRoot, "data/routes");
const index = JSON.parse(await readFile(resolve(routeDir, "index.json"), "utf8"));
const indexFields = ["schema_version", "version", "updated_at", "scope", "routes"];

const required = [
  "schema_version",
  "id",
  "slug",
  "title",
  "short_title",
  "subtitle",
  "status",
  "status_label",
  "priority",
  "stage",
  "progress",
  "owner",
  "updated_at",
  "one_liner",
  "review",
  "innovations",
  "methods",
  "decisions",
  "evidence",
  "updates",
  "milestones",
  "risks",
  "metrics",
  "next_actions",
  "references",
];

const arrayFields = [
  "review",
  "innovations",
  "methods",
  "decisions",
  "evidence",
  "updates",
  "milestones",
  "risks",
  "metrics",
  "next_actions",
  "references",
];

const errors = [];
const ids = new Set();
const recordIds = new Set();
const slugs = new Set();
const isoDate = /^\d{4}-\d{2}-\d{2}$/;
const allowed = {
  routeStatus: new Set(["priority", "active", "gated", "preparation", "deferred", "research", "independent-poc"]),
  priority: new Set(["P0", "P1", "P2", "P3"]),
  decisionStatus: new Set(["accepted", "provisional", "open", "rejected"]),
  evidenceStatus: new Set(["verified", "partial", "pending", "gap"]),
  evidenceType: new Set(["literature", "repository", "benchmark", "experiment", "analysis", "gap"]),
  milestoneStatus: new Set(["done", "in-progress", "planned", "blocked"]),
  riskLevel: new Set(["low", "medium", "high"]),
  referenceType: new Set(["prd", "review", "code", "paper", "official"]),
};

function isRecord(value) {
  return value !== null && typeof value === "object" && !Array.isArray(value);
}

function isCalendarDate(value) {
  if (typeof value !== "string" || !isoDate.test(value)) return false;
  const time = Date.parse(value);
  return Number.isFinite(time) && new Date(time).toISOString().slice(0, 10) === value;
}

function requireFields(file, kind, record, fields) {
  if (!isRecord(record)) {
    errors.push(`${file}: ${kind} must be an object`);
    return false;
  }
  for (const field of fields) {
    if (!(field in record) || record[field] === "" || record[field] === null) {
      errors.push(`${file}: ${kind} missing ${field}`);
    }
  }
  return true;
}

function rejectUnknown(file, kind, record, fields) {
  if (!isRecord(record)) return;
  const allowedFields = new Set(fields);
  for (const field of Object.keys(record)) {
    if (!allowedFields.has(field)) errors.push(`${file}: ${kind} has unknown field ${field}`);
  }
}

function requireStringFields(file, kind, record, fields) {
  if (!isRecord(record)) return;
  for (const field of fields) {
    if (typeof record[field] !== "string" || record[field].trim() === "") {
      errors.push(`${file}: ${kind}.${field} must be a non-empty string`);
    }
  }
}

function requireStringArray(file, kind, value, { allowEmpty = false } = {}) {
  if (!Array.isArray(value) || (!allowEmpty && value.length === 0)) {
    errors.push(`${file}: ${kind} must be ${allowEmpty ? "an array" : "a non-empty array"}`);
    return false;
  }
  if (value.some((item) => typeof item !== "string" || item.trim() === "")) {
    errors.push(`${file}: ${kind} must contain only non-empty strings`);
    return false;
  }
  return true;
}

async function validateLocalLink(file, url, label) {
  if (typeof url !== "string" || url.trim() === "" || /^https?:\/\//.test(url)) return;
  try {
    await stat(resolve(dashboardRoot, url));
  } catch {
    errors.push(`${file}: missing local ${label} ${url}`);
  }
}

rejectUnknown("index.json", "index", index, indexFields);
requireFields("index.json", "index", index, indexFields);
const safeIndex = isRecord(index) ? index : {};
requireStringFields("index.json", "index", safeIndex, ["schema_version", "version", "updated_at", "scope"]);
if (safeIndex.schema_version !== "1.0") errors.push("index.json: schema_version must be 1.0");
if (!isCalendarDate(safeIndex.updated_at)) errors.push("index.json: updated_at must be a valid YYYY-MM-DD date");
const routeEntries = Array.isArray(safeIndex.routes) ? safeIndex.routes : [];
if (!Array.isArray(safeIndex.routes)) errors.push("index.json: routes must be an array");
for (const [entryIndex, entry] of routeEntries.entries()) {
  const fields = ["id", "file"];
  requireFields("index.json", `routes[${entryIndex}]`, entry, fields);
  rejectUnknown("index.json", `routes[${entryIndex}]`, entry, fields);
  requireStringFields("index.json", `routes[${entryIndex}]`, entry, fields);
  if (isRecord(entry) && entry.file !== `${entry.id}.json`) {
    errors.push(`index.json: routes[${entryIndex}].file must be ${entry.id}.json`);
  }
}

for (const entry of routeEntries) {
  if (!isRecord(entry) || typeof entry.file !== "string") continue;
  if (entry.file !== `${entry.id}.json`) continue;
  const path = resolve(routeDir, entry.file);
  const route = JSON.parse(await readFile(path, "utf8"));
  if (!isRecord(route)) {
    errors.push(`${entry.file}: route must be an object`);
    continue;
  }
  for (const key of required) {
    if (!(key in route)) errors.push(`${entry.file}: missing ${key}`);
  }
  rejectUnknown(entry.file, "route", route, required);
  requireStringFields(entry.file, "route", route, [
    "schema_version", "id", "slug", "title", "short_title", "subtitle", "status",
    "status_label", "priority", "stage", "owner", "updated_at", "one_liner",
  ]);
  if (route.schema_version !== "1.0") errors.push(`${entry.file}: schema_version must be 1.0`);
  if (typeof route.slug !== "string" || !/^[a-z0-9-]+$/.test(route.slug)) {
    errors.push(`${entry.file}: invalid slug ${route.slug}`);
  }
  if (entry.id !== route.id) errors.push(`${entry.file}: index id ${entry.id} != route id ${route.id}`);
  if (ids.has(route.id)) errors.push(`${entry.file}: duplicate route id ${route.id}`);
  ids.add(route.id);
  if (slugs.has(route.slug)) errors.push(`${entry.file}: duplicate slug ${route.slug}`);
  slugs.add(route.slug);
  if (!allowed.routeStatus.has(route.status)) errors.push(`${entry.file}: invalid route status ${route.status}`);
  if (!allowed.priority.has(route.priority)) errors.push(`${entry.file}: invalid priority ${route.priority}`);
  if (!isCalendarDate(route.updated_at)) errors.push(`${entry.file}: updated_at must be a valid YYYY-MM-DD date`);
  if (!Number.isInteger(route.progress) || route.progress < 0 || route.progress > 100) {
    errors.push(`${entry.file}: progress must be an integer in [0,100]`);
  }
  let arraysValid = true;
  for (const key of arrayFields) {
    if (!Array.isArray(route[key]) || route[key].length === 0) {
      errors.push(`${entry.file}: ${key} must be a non-empty array`);
      arraysValid = false;
    }
  }
  if (!arraysValid) continue;
  if (route.review.length < 2) errors.push(`${entry.file}: review must contain at least two sections`);
  requireStringArray(entry.file, "innovations", route.innovations);
  for (const record of [...route.decisions, ...route.evidence, ...route.updates, ...route.milestones]) {
    if (!isRecord(record)) {
      errors.push(`${entry.file}: versioned record must be an object`);
      continue;
    }
    const qualified = `${route.id}/${record.id}`;
    if (recordIds.has(qualified)) errors.push(`${entry.file}: duplicate record id ${qualified}`);
    recordIds.add(qualified);
  }
  for (const [index, item] of route.review.entries()) {
    const fields = ["heading", "paragraphs"];
    if (!requireFields(entry.file, `review[${index}]`, item, fields)) continue;
    rejectUnknown(entry.file, `review[${index}]`, item, fields);
    requireStringFields(entry.file, `review[${index}]`, item, ["heading"]);
    requireStringArray(entry.file, `review[${index}].paragraphs`, item.paragraphs);
  }
  for (const [index, item] of route.methods.entries()) {
    const fields = [
      "phase", "stage", "status", "name", "purpose", "inputs", "outputs", "exit_criteria",
    ];
    if (!requireFields(entry.file, `method[${index}]`, item, fields)) continue;
    rejectUnknown(entry.file, `method[${index}]`, item, fields);
    requireStringFields(entry.file, `method[${index}]`, item, fields.filter((field) => field !== "phase"));
    if (!Number.isInteger(item.phase) || item.phase < 1) errors.push(`${entry.file}: invalid method phase`);
  }
  for (const item of route.decisions) {
    const fields = [
      "id", "date", "status", "title", "decision", "rationale", "owner",
    ];
    if (!requireFields(entry.file, `decision ${item?.id ?? "?"}`, item, fields)) continue;
    rejectUnknown(entry.file, `decision ${item.id ?? "?"}`, item, fields);
    requireStringFields(entry.file, `decision ${item.id ?? "?"}`, item, fields);
    if (!allowed.decisionStatus.has(item.status)) errors.push(`${entry.file}: invalid decision status ${item.status}`);
    if (!isCalendarDate(item.date)) errors.push(`${entry.file}: invalid decision date ${item.date}`);
  }
  for (const item of route.evidence) {
    const fields = [
      "id", "type", "status", "title", "claim", "source_label", "source_url", "limitations", "updated_at",
    ];
    if (!requireFields(entry.file, `evidence ${item?.id ?? "?"}`, item, fields)) continue;
    rejectUnknown(entry.file, `evidence ${item.id ?? "?"}`, item, fields);
    requireStringFields(entry.file, `evidence ${item.id ?? "?"}`, item, fields);
    if (!allowed.evidenceStatus.has(item.status)) errors.push(`${entry.file}: invalid evidence status ${item.status}`);
    if (!allowed.evidenceType.has(item.type)) errors.push(`${entry.file}: invalid evidence type ${item.type}`);
    if (!isCalendarDate(item.updated_at)) errors.push(`${entry.file}: invalid evidence date ${item.updated_at}`);
    await validateLocalLink(entry.file, item.source_url, "evidence source");
  }
  const evidenceIds = new Set(route.evidence.filter(isRecord).map((evidence) => evidence.id));
  for (const item of route.updates) {
    const fields = ["id", "date", "summary", "changes", "evidence_refs"];
    if (!requireFields(entry.file, `update ${item?.id ?? "?"}`, item, fields)) continue;
    rejectUnknown(entry.file, `update ${item.id ?? "?"}`, item, fields);
    requireStringFields(entry.file, `update ${item.id ?? "?"}`, item, ["id", "date", "summary"]);
    if (!isCalendarDate(item.date)) errors.push(`${entry.file}: invalid update date ${item.date}`);
    requireStringArray(entry.file, `update ${item.id ?? "?"}.changes`, item.changes);
    const refsValid = requireStringArray(
      entry.file, `update ${item.id ?? "?"}.evidence_refs`, item.evidence_refs, { allowEmpty: true },
    );
    if (!refsValid) continue;
    for (const evidenceRef of item.evidence_refs) {
      if (!evidenceIds.has(evidenceRef)) {
        errors.push(`${entry.file}: update ${item.id ?? "?"} has unknown evidence ref ${evidenceRef}`);
      }
    }
  }
  for (const item of route.milestones) {
    const fields = [
      "id", "title", "status", "definition_of_done", "target_window", "dependencies",
    ];
    if (!requireFields(entry.file, `milestone ${item?.id ?? "?"}`, item, fields)) continue;
    rejectUnknown(entry.file, `milestone ${item.id ?? "?"}`, item, fields);
    requireStringFields(entry.file, `milestone ${item.id ?? "?"}`, item, fields.filter((field) => field !== "dependencies"));
    if (!allowed.milestoneStatus.has(item.status)) errors.push(`${entry.file}: invalid milestone status ${item.status}`);
    requireStringArray(entry.file, `milestone ${item.id ?? "?"}.dependencies`, item.dependencies, { allowEmpty: true });
  }
  for (const [index, item] of route.risks.entries()) {
    const fields = ["level", "title", "mitigation"];
    if (!requireFields(entry.file, `risk[${index}]`, item, fields)) continue;
    rejectUnknown(entry.file, `risk[${index}]`, item, fields);
    requireStringFields(entry.file, `risk[${index}]`, item, fields);
    if (!allowed.riskLevel.has(item.level)) errors.push(`${entry.file}: invalid risk level ${item.level}`);
  }
  for (const [index, item] of route.metrics.entries()) {
    const fields = ["name", "target", "gate"];
    if (!requireFields(entry.file, `metric[${index}]`, item, fields)) continue;
    rejectUnknown(entry.file, `metric[${index}]`, item, fields);
    requireStringFields(entry.file, `metric[${index}]`, item, fields);
  }
  for (const [index, item] of route.next_actions.entries()) {
    const fields = ["title", "owner", "when", "blocked_by"];
    if (!requireFields(entry.file, `next_action[${index}]`, item, fields)) continue;
    rejectUnknown(entry.file, `next_action[${index}]`, item, fields);
    requireStringFields(entry.file, `next_action[${index}]`, item, fields);
  }
  for (const reference of route.references) {
    const fields = ["label", "url", "type"];
    if (!requireFields(entry.file, "reference", reference, fields)) continue;
    rejectUnknown(entry.file, "reference", reference, fields);
    requireStringFields(entry.file, "reference", reference, fields);
    if (!allowed.referenceType.has(reference.type)) errors.push(`${entry.file}: invalid reference type ${reference.type}`);
    await validateLocalLink(entry.file, reference.url, "reference");
  }
}

const indexedFiles = new Set(routeEntries.filter(isRecord).map((entry) => entry.file));
const unindexed = (await readdir(routeDir)).filter(
  (file) => file.endsWith(".json") && file !== "index.json" && !indexedFiles.has(file),
);
if (unindexed.length) errors.push(`unindexed route files: ${unindexed.join(",")}`);

if (ids.size !== 8 || !["03", "04", "05", "06", "07", "08", "09", "10"].every((id) => ids.has(id))) {
  errors.push(`route set must be exactly 03–10; observed ${[...ids].join(",")}`);
}

try {
  await stat(resolve(repoRoot, "route-dashboard/index.html"));
} catch {
  errors.push("dashboard entrypoint is missing");
}

if (errors.length) {
  console.error(errors.join("\n"));
  process.exit(1);
}

console.log(`Validated ${ids.size} routes and ${recordIds.size} versioned records.`);
