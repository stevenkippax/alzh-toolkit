import { readFile } from 'node:fs/promises';
import { join } from 'node:path';
import { createHash } from 'node:crypto';
import { McpServer, createMcpHandler } from '@modelcontextprotocol/server';
import { z } from 'zod';

const canonical = 'https://map.alzh.ai';
const dataUrl = `${canonical}/research/data/`;
const annotations = {readOnlyHint: true, destructiveHint: false, idempotentHint: true, openWorldHint: false};
const shared = new Map();

// Vercel includes these snapshot files with the function. Only validated NCT IDs enter paths.
function readAsset(name) {
  return readFile(join(process.cwd(), 'research', 'data', name));
}
function load(name) {
  if (!shared.has(name)) {
    const value = readAsset(name).then(raw => JSON.parse(raw)).catch(error => {
      shared.delete(name);
      throw error;
    });
    shared.set(name, value);
  }
  return shared.get(name);
}
function page(rows, offset, limit) {
  return {total: rows.length, offset, next_offset: offset + limit < rows.length ? offset + limit : null,
    items: rows.slice(offset, offset + limit)};
}
function fields(row, names) {
  return Object.fromEntries(names.filter(key => key in row).map(key => [key, row[key]]));
}
function excerpt(value, max = 360) {
  return typeof value === 'string' && value.length > max ? value.slice(0, max - 1) + '…' : value;
}
function shortFields(row, names) {
  return Object.fromEntries(Object.entries(fields(row, names)).map(([k, v]) => [k, excerpt(v)]));
}
function measureSummary(m) {
  const groups = page(m.groups, 0, 8), estimates = page(m.analyses, 0, 4), values = page(m.values, 0, 8);
  return {...shortFields(m, ['measure_index','title','time_frame','units','param_type','dispersion_type','population','reporting_status']),
    groups: {...groups, items: groups.items.map(g => shortFields(g, ['id','title']))},
    denominators: m.denominators.slice(0, 3).map(d => ({units: excerpt(d.units), total_groups: d.counts?.length ?? 0, counts: (d.counts ?? []).slice(0, 8)})),
    analyses: {...estimates, items: estimates.items.map(a => ({...shortFields(a, ['method','test_type','estimate_type','estimate','p_value','ci_pct','ci_low','ci_high','nominal_relation']), group_ids: JSON.parse(a.group_ids || '[]').slice(0, 8)}))},
    group_values: {...values, items: values.items.map(v => shortFields(v, ['group_id','class_label','category_label','value','spread','lower_limit','upper_limit']))}};
}
function buildServer() {
  const server = new McpServer({name: 'alzh-map', version: '0.3.0'});
  function tool(name, description, schema, query) {
    server.registerTool(name, {description, inputSchema: z.strictObject(schema), annotations}, async args => {
      try {
        const result = await query(args);
        return {content: [{type: 'text', text: JSON.stringify(result)}], structuredContent: result};
      } catch (error) {
        console.error('Snapshot read failed for', name, error.code ?? error.name);
        return {isError: true, content: [{type: 'text', text: 'The requested snapshot data could not be read.'}]};
      }
    });
  }
  const offset = z.int().min(0).max(10000000).default(0);
  tool('research_case', 'Read the external TREM2, clinical efficacy or raw brain RNA study result with sources, limitations and downloadable comparisons.',
    {case: z.enum(['trem2', 'clinical', 'rna'])}, async args => (await load('case-index.json'))[args.case]);
  tool('compare_targets', 'Compare published evidence counts for up to eight gene symbols or Ensembl gene IDs. Null denotes missing coverage.',
    {genes: z.array(z.string().trim().regex(/^[A-Za-z0-9_.-]{1,40}$/)).min(1).max(8)}, async ({genes}) => {
      const keys = [...new Set(genes.map(g => g.toUpperCase()))];
      const matches = (await load('targets.json')).filter(t => keys.includes(t.symbol?.toUpperCase()) || keys.includes(t.gene_id));
      const found = new Set(matches.flatMap(t => [t.symbol?.toUpperCase(), t.gene_id]));
      return {targets: matches, missing: keys.filter(key => !found.has(key)), artifact: dataUrl + 'targets.json'};
    });
  tool('regional_colocalisation', 'Read a precomputed AD GWAS–CSF TREM2 protein analysis at the MS4A region on chromosome 11, including prior sensitivity and study diagnostics. H4 is conditional on the stated model.',
    {analysis_id: z.string().regex(/^[A-Za-z0-9_-]{1,80}$/).default('main')}, async ({analysis_id}) => {
      const all = await load('regional-coloc.json');
      const selected = all.filter(r => r.analysis_id === analysis_id);
      const analyses = [...new Set(selected.map(r => r.analysis_id))].map(id => {
        const rows = selected.filter(r => r.analysis_id === id);
        const {diagnostics, ...first} = rows[0];
        return {...fields(first, ['analysis_id','gene_symbol','region','n_shared','n_disease','n_protein','sd_disease','sd_protein','known_from','source_id']),
          priors_and_posteriors: rows.map(r => fields(r, ['p1','p2','p12','h0','h1','h2','h3','h4'])), diagnostics: JSON.parse(diagnostics)};
      });
      return {sensitivity: all.map(r => fields(r, ['analysis_id','region','n_shared','p12','sd_disease','sd_protein','h3','h4'])), analyses, artifact: dataUrl + 'regional-coloc.json'};
    });
  tool('locus_benchmark', 'Return the retrospective EADB positional recurrence benchmark, cutoff, named-cohort sensitivity and ranking statistics.', {}, async () => {
    const result = await load('benchmark.json');
    if (!result) return {status: 'unavailable', artifact: dataUrl + 'benchmark.json'};
    const {loci, ...report} = result;
    return {...report, scored_loci: loci?.length ?? 0, artifact: dataUrl + 'benchmark.json'};
  });
  tool('trial_primary_results', 'Retrieve posted primary endpoints from a ClinicalTrials.gov trial. Each page includes up to two measures with bounded groups, values, estimates, confidence intervals and p values. The full artifact contains all reported rows.',
    {nct_id: z.string().trim().toUpperCase().regex(/^NCT[0-9]{8}$/), offset}, async ({nct_id, offset}) => {
      const file = `trial/${nct_id}.json`;
      const manifest = await load('manifest.json');
      if (!Object.hasOwn(manifest.files, file)) return {available: false, nct_id, registry_url: `https://clinicaltrials.gov/study/${nct_id}`};
      const record = JSON.parse(await readAsset(file));
      const primary = page(record.measures.filter(m => m.measure_type === 'PRIMARY'), offset, 2);
      return {available: true, ...fields(record, ['trial_id','title','status','phase','why_stopped','first_posted','known_from','date_basis','url','source_id']),
        primary_measures: {...primary, items: primary.items.map(measureSummary)}, artifact: dataUrl + file, sha256: manifest.files[file].sha256};
    });
  tool('snapshot_provenance', 'Inspect the build timestamp, inventory, manifest digest and source licence/version/retrieval records. Filter by an exact source ID or page all sources.',
    {source_id: z.string().regex(/^[A-Za-z0-9_.-]{1,100}$/).optional(), offset}, async ({source_id, offset}) => {
      const [manifest, sources, raw] = await Promise.all([load('manifest.json'), load('sources.json'), readAsset('manifest.json')]);
      const selected = source_id ? sources.filter(r => r.source_id === source_id) : sources;
      return {...fields(manifest, ['schema_version','built_at','counts']), manifest_sha256: createHash('sha256').update(raw).digest('hex'),
        manifest_url: dataUrl + 'manifest.json', sources: page(selected, offset, 5), sources_url: dataUrl + 'sources.json'};
    });
  tool('dated_evidence', 'Page recorded release or publication events on or before an inclusive date, newest first. Each event includes its date basis. This query does not reconstruct historical versions of the underlying records.',
    {as_of: z.iso.date(), kind: z.string().regex(/^[a-z_]{1,40}$/).optional(), offset, limit: z.int().min(1).max(25).default(10)}, async ({as_of, kind, offset, limit}) => {
      const rows = (await load('history.json')).filter(r => r.known_from <= as_of && (!kind || kind === r.kind));
      return {as_of, kind: kind ?? null, ...page(rows, offset, limit), artifact: dataUrl + 'history.json'};
    });
  return server;
}
function allowedOrigin(origin) {
  if (origin === canonical) return true;
  const deployed = process.env.VERCEL_URL;
  return Boolean(deployed && /^[\w.-]+\.vercel\.app$/i.test(deployed) && origin === `https://${deployed}`);
}
const protocol = createMcpHandler(buildServer, {legacy: 'stateless', responseMode: 'json', maxRequestBodySize: 16384, maxSubscriptions: 0});
export default {
  async fetch(request) {
    const headers = new Headers({'Cache-Control': 'no-store', 'Vercel-CDN-Cache-Control': 'no-store', 'Vary': 'Origin'});
    const origin = request.headers.get('Origin');
    if (origin && !allowedOrigin(origin)) {
      return Response.json({jsonrpc: '2.0', id: null, error: {code: -32000, message: 'Origin is not allowed.'}}, {status: 403, headers});
    }
    if (origin) headers.set('Access-Control-Allow-Origin', origin);
    if (request.method === 'OPTIONS') {
      headers.set('Access-Control-Allow-Methods', 'POST, OPTIONS');
      headers.set('Access-Control-Allow-Headers', 'Accept, Content-Type, MCP-Protocol-Version, MCP-Method, MCP-Name, MCP-Session-Id');
      return new Response(null, {status: 204, headers});
    }
    if (request.method !== 'POST') {
      headers.set('Allow', 'POST, OPTIONS');
      return Response.json({jsonrpc: '2.0', id: null, error: {code: -32000, message: 'Use POST for MCP requests.'}}, {status: 405, headers});
    }
    const response = await protocol.fetch(request);
    for (const [key, value] of headers) response.headers.set(key, value);
    return response;
  }
};
