// Run against a generated site with the locked Node dependencies installed in its root.
import assert from 'node:assert/strict';
import { createServer } from 'node:http';
import { createRequire } from 'node:module';
import { resolve } from 'node:path';
import { pathToFileURL } from 'node:url';
import { Readable } from 'node:stream';

if (!process.argv[2]) throw new Error('Pass the generated site directory.');
const site = resolve(process.argv[2]);
process.chdir(site);
const require = createRequire(resolve(site, 'package.json'));
const { Client, StreamableHTTPClientTransport } = require('@modelcontextprotocol/client');
const { default: handler } = await import(pathToFileURL(resolve(site, 'api/mcp.mjs')));
const listener = createServer(async (req, res) => {
  try {
    const input = {method: req.method, headers: req.headers};
    if (req.method === 'POST') Object.assign(input, {body: Readable.toWeb(req), duplex: 'half'});
    const response = await handler.fetch(new Request(`http://127.0.0.1${req.url}`, input));
    res.writeHead(response.status, Object.fromEntries(response.headers));
    res.end(Buffer.from(await response.arrayBuffer()));
  } catch (error) {
    console.error(error);
    res.writeHead(500).end();
  }
});
await new Promise(done => listener.listen(0, '127.0.0.1', done));
const endpoint = new URL(`http://127.0.0.1:${listener.address().port}/api/mcp/`);
try {
  for (const mode of ['legacy', {pin: '2026-07-28'}]) {
    const client = new Client({name: 'alzh-map-smoke', version: '1'}, {versionNegotiation: {mode}});
    try {
      await client.connect(new StreamableHTTPClientTransport(endpoint));
      const listed = (await client.listTools()).tools.map(t => t.name);
      assert.deepEqual(listed.sort(), ['compare_targets','dated_evidence','locus_benchmark','regional_colocalisation','research_case','snapshot_provenance','trial_primary_results']);
      const call = async (name, args) => {
        const result = await client.callTool({name, arguments: args});
        assert.ok(!result.isError, JSON.stringify(result.content));
        assert.ok(result.structuredContent);
        return result.structuredContent;
      };
      const targets = await call('compare_targets', {genes: ['trem2','ENSG00000130203','MISSING__TEST']});
      assert.deepEqual(targets.targets.map(t => t.symbol).sort(), ['APOE','TREM2']);
      assert.deepEqual(targets.missing, ['MISSING__TEST']);
      const coloc = await call('regional_colocalisation', {});
      assert.ok(coloc.analyses[0].n_shared > 1000);
      assert.equal(coloc.analyses[0].diagnostics.disease_accession, 'GCST90704646');
      assert.ok(coloc.sensitivity.some(x => x.analysis_id === 'lower_shared_prior'));
      const benchmark = await call('locus_benchmark', {});
      assert.equal(benchmark.cutoff, '2025-10-22');
      assert.ok(benchmark.scored_loci > 100);
      const trial = await call('trial_primary_results', {nct_id: 'NCT03114657'});
      const primary = trial.primary_measures.items[0];
      assert.equal(primary.analyses.items[0].estimate, '1.30');
      assert.equal(primary.analyses.items[0].ci_high, '2.60');
      assert.deepEqual(primary.analyses.items[0].group_ids, primary.groups.items.map(g => g.id));
      const aducanumab = await call('trial_primary_results', {nct_id:'NCT02484547'});
      assert.deepEqual(aducanumab.primary_measures.items[0].analyses.items.map(a => a.p_value), ['0.0901','0.0120']);
      assert.equal((await call('trial_primary_results', {nct_id:'NCT00000000'})).available, false);
      const source = await call('snapshot_provenance', {source_id: 'ctgov_results'});
      assert.equal(source.sources.items[0].source_id, 'ctgov_results');
      assert.match(source.manifest_sha256, /^[0-9a-f]{64}$/);
      const evidence = await call('research_case', {case:'trem2'});
      assert.match(evidence.finding, /Gothenburg/);
      assert.match(evidence.tsv, /trem2\.tsv$/);
      const earlier = await call('dated_evidence', {as_of: '2020-01-01', kind: 'paper', limit: 2});
      assert.equal(earlier.items.length, 2);
      assert.equal(earlier.next_offset, 2);
      assert.ok(earlier.items.every(r => r.known_from <= '2020-01-01' && r.kind === 'paper'));
      assert.ok((await client.callTool({name:'trial_primary_results',arguments:{nct_id:'../../manifest'}})).isError);
      console.log(`${typeof mode === 'string' ? mode : mode.pin}: 7 tools, real snapshot, missing and invalid inputs passed`);
    } finally { await client.close(); }
  }
  const get = await fetch(endpoint);
  assert.equal(get.status, 405);
  assert.equal(get.headers.get('cache-control'), 'no-store');
  const forbidden = await fetch(endpoint, {method:'POST', headers:{origin:'https://example.org'}});
  assert.equal(forbidden.status, 403);
  assert.equal((await forbidden.json()).error.message, 'Origin is not allowed.');
  const malformed = await fetch(endpoint, {method:'POST', headers:{accept:'application/json, text/event-stream','content-type':'application/json'},body:'{' });
  assert.equal(malformed.status, 400);
  assert.equal(malformed.headers.get('cache-control'), 'no-store');
  const large = await fetch(endpoint, {method:'POST', headers:{accept:'application/json, text/event-stream','content-type':'application/json'},body:' '.repeat(17000)});
  assert.equal(large.status, 413);
  console.log('Origin, invalid JSON, request size and no-store checks passed');
} finally { await new Promise(done => listener.close(done)); }
