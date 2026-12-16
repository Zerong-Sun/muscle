import assert from "node:assert/strict";
import { cp, mkdtemp, readFile, rm, symlink, writeFile } from "node:fs/promises";
import { tmpdir } from "node:os";
import { dirname, join, resolve } from "node:path";
import { spawnSync } from "node:child_process";
import test from "node:test";
import { fileURLToPath } from "node:url";

const dashboardRoot = resolve(dirname(fileURLToPath(import.meta.url)), "..");
const repoRoot = resolve(dashboardRoot, "..");

async function fixture() {
  const root = await mkdtemp(join(tmpdir(), "muscle-route-validator-"));
  const dashboard = join(root, "archive", "route-dashboard");
  await cp(dashboardRoot, dashboard, { recursive: true });
  await symlink(resolve(repoRoot, "../p0"), join(root, "p0"));
  for (const directory of [ "routes", "prd", "literature"]) {
    await symlink(join(repoRoot, directory), join(root, "archive", directory));
  }
  return {
    root,
    dashboard,
    index: join(dashboard, "data/routes/index.json"),
    route03: join(dashboard, "data/routes/03.json"),
  };
}

function validate(dashboard) {
  return spawnSync(process.execPath, [join(dashboard, "scripts/validate-data.mjs")], {
    cwd: dirname(dashboard),
    encoding: "utf8",
  });
}

test("validator accepts the current complete portfolio", async (context) => {
  const copy = await fixture();
  context.after(() => rm(copy.root, { recursive: true, force: true }));
  const result = validate(copy.dashboard);
  assert.equal(result.status, 0, result.stderr);
  assert.match(result.stdout, /Validated 8 routes and 80 versioned records/);
});

test("validator rejects unknown fields and broken evidence references", async (context) => {
  const copy = await fixture();
  context.after(() => rm(copy.root, { recursive: true, force: true }));
  const record = JSON.parse(await readFile(copy.route03, "utf8"));
  record.unexpected_field = true;
  record.updates[0].evidence_refs.push("E03-999");
  await writeFile(copy.route03, `${JSON.stringify(record, null, 2)}\n`);

  const result = validate(copy.dashboard);
  assert.notEqual(result.status, 0);
  assert.match(result.stderr, /route has unknown field unexpected_field/);
  assert.match(result.stderr, /unknown evidence ref E03-999/);
});

test("validator reports malformed nested records without crashing", async (context) => {
  const copy = await fixture();
  context.after(() => rm(copy.root, { recursive: true, force: true }));
  const record = JSON.parse(await readFile(copy.route03, "utf8"));
  record.review[0] = null;
  await writeFile(copy.route03, `${JSON.stringify(record, null, 2)}\n`);

  const result = validate(copy.dashboard);
  assert.notEqual(result.status, 0);
  assert.match(result.stderr, /review\[0\] must be an object/);
  assert.doesNotMatch(result.stderr, /TypeError/);
});

test("validator reports a null index without crashing", async (context) => {
  const copy = await fixture();
  context.after(() => rm(copy.root, { recursive: true, force: true }));
  await writeFile(copy.index, "null\n");

  const result = validate(copy.dashboard);
  assert.notEqual(result.status, 0);
  assert.match(result.stderr, /index must be an object/);
  assert.doesNotMatch(result.stderr, /TypeError/);
});

test("validator rejects unsafe entry paths without reading outside the route directory", async (context) => {
  const copy = await fixture();
  context.after(() => rm(copy.root, { recursive: true, force: true }));
  const index = JSON.parse(await readFile(copy.index, "utf8"));
  index.routes[0].file = "nested/03.json";
  await writeFile(copy.index, `${JSON.stringify(index, null, 2)}\n`);

  const result = validate(copy.dashboard);
  assert.notEqual(result.status, 0);
  assert.match(result.stderr, /file must be 03.json/);
  assert.doesNotMatch(result.stderr, /ENOENT|TypeError/);
});

test("validator rejects invalid nested field types without crashing", async (context) => {
  const copy = await fixture();
  context.after(() => rm(copy.root, { recursive: true, force: true }));
  const record = JSON.parse(await readFile(copy.route03, "utf8"));
  record.milestones[0].dependencies = "GPU";
  record.evidence[0].source_url = { href: "https://example.com" };
  record.updates[0].evidence_refs = 42;
  await writeFile(copy.route03, `${JSON.stringify(record, null, 2)}\n`);

  const result = validate(copy.dashboard);
  assert.notEqual(result.status, 0);
  assert.match(result.stderr, /dependencies must be an array/);
  assert.match(result.stderr, /source_url must be a non-empty string/);
  assert.match(result.stderr, /evidence_refs must be an array/);
  assert.doesNotMatch(result.stderr, /TypeError/);
});

test("validator rejects impossible calendar dates and unsupported route fields", async (context) => {
  const copy = await fixture();
  context.after(() => rm(copy.root, { recursive: true, force: true }));
  const record = JSON.parse(await readFile(copy.route03, "utf8"));
  record.schema_version = "2.0";
  record.slug = "Invalid slug";
  record.review = record.review.slice(0, 1);
  record.decisions[0].date = "2025-02-29";
  record.evidence[0].type = "unlisted-type";
  record.updates[0].date = "2024-02-29";
  record.references[0].type = "nonstandard";
  record.updated_at = "2026-04-31";
  await writeFile(copy.route03, `${JSON.stringify(record, null, 2)}\n`);

  const result = validate(copy.dashboard);
  assert.equal(result.status, 1);
  assert.match(result.stderr, /schema_version must be 1\.0/);
  assert.match(result.stderr, /invalid slug/);
  assert.match(result.stderr, /review must contain at least two sections/);
  assert.match(result.stderr, /invalid decision date 2025-02-29/);
  assert.match(result.stderr, /invalid evidence type unlisted-type/);
  assert.match(result.stderr, /invalid reference type nonstandard/);
  assert.match(result.stderr, /updated_at must be a valid YYYY-MM-DD date/);
  assert.doesNotMatch(result.stderr, /invalid update date 2024-02-29/);
});
