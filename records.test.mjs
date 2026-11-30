import assert from 'node:assert/strict';
import { readFile } from 'node:fs/promises';
import { test } from 'node:test';

test("独立欧拉会违反杆长；两版的同一步可晚到。", async () => {
  const source = new URL('./fixtures/records.json', import.meta.url);
  const records = JSON.parse(await readFile(source, 'utf8'));
  assert.ok(Math.hypot(...records.events[1].position)-records.radius>records.contracts.geometry);
  assert.notEqual(records.events[1].generation,records.events[2].generation);
});
