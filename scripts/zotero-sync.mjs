/**
 * Zotero Master Library Sync Pipeline
 * -----------------------------------
 * Keeps Zotero as the human-editable master copy of Daren Card's publications:
 *
 *   1. --discover  Checks ORCID + OpenAlex for DOIs/titles not yet in Zotero
 *                  and creates new Zotero items tagged `auto-imported` & `needs-review`
 *                  (NEVER overwrites existing Zotero items you edited manually).
 *   2. --export    Reads your curated Zotero collection (master copy) via Web API v3
 *                  and regenerates src/data/publications.json, matching PDFs inside
 *                  public/assets/pdfs/ using the FirstAuthor_Year_Journal_Title.pdf convention.
 *   3. --dry-run   Compares ORCID + OpenAlex against local src/data/publications.json
 *                  without requiring Zotero API credentials.
 *
 * Required environment variables for --discover / --export:
 *   ZOTERO_LIBRARY_ID       (numeric user or group ID)
 *   ZOTERO_API_KEY          (private key with read/write library access)
 * Optional:
 *   ZOTERO_LIBRARY_TYPE     ("users" [default] or "groups")
 *   ZOTERO_COLLECTION_KEY   (specific Zotero collection key for your publications)
 *   ORCID_ID                (defaults to 0000-0002-1629-5726)
 */

import { readFileSync, writeFileSync, readdirSync, existsSync } from 'node:fs';
import { join } from 'node:path';

const MODE = process.argv.includes('--discover')
  ? 'discover'
  : process.argv.includes('--export')
  ? 'export'
  : 'dry-run';

const ORCID = process.env.ORCID_ID || '0000-0002-1629-5726';
const ZOTERO_ID = process.env.ZOTERO_LIBRARY_ID;
const ZOTERO_KEY = process.env.ZOTERO_API_KEY;
const ZOTERO_TYPE = process.env.ZOTERO_LIBRARY_TYPE || 'users';
const ZOTERO_COLLECTION = process.env.ZOTERO_COLLECTION_KEY || '';
const PUBS_FILE = join(process.cwd(), 'src', 'data', 'publications.json');
const PDF_DIR = join(process.cwd(), 'public', 'assets', 'pdfs');

function normDoi(doi = '') {
  return doi.replace(/^https?:\/\/(dx\.)?doi\.org\//i, '').trim().toLowerCase();
}

function normTitle(t = '') {
  return t.toLowerCase().replace(/[^a-z0-9]+/g, ' ').trim();
}

async function fetchJson(url, headers = {}) {
  const res = await fetch(url, {
    headers: {
      'User-Agent': 'darencard.net-zotero-sync/1.0',
      ...headers,
    },
  });
  if (!res.ok) throw new Error(`HTTP ${res.status} for ${url}`);
  return res.json();
}

async function fetchOrcidAndOpenAlex() {
  const author = await fetchJson(`https://api.openalex.org/authors/https://orcid.org/${ORCID}`);
  const authorId = author.id.split('/').pop();
  const data = await fetchJson(
    `https://api.openalex.org/works?filter=author.id:${authorId}&per-page=200`
  );
  const works = (data.results || []).map((w) => ({
    title: w.title || '',
    doi: normDoi(w.doi || ''),
    year: w.publication_year || null,
    journal: w.primary_location?.source?.display_name || '',
    volume: w.biblio?.volume || '',
    issue: w.biblio?.issue || '',
    pages: [w.biblio?.first_page, w.biblio?.last_page].filter(Boolean).join('-'),
    authors: (w.authorships || []).map((a) => {
      const parts = (a.author?.display_name || '').trim().split(/\s+/);
      const lastName = parts.pop() || '';
      const firstName = parts.join(' ');
      return { creatorType: 'author', firstName, lastName };
    }),
    url: w.doi || w.primary_location?.landing_page_url || '',
    openAlexId: w.id,
  }));

  // Also grab any DOIs from ORCID public works API not in OpenAlex
  try {
    const orcidData = await fetchJson(`https://pub.orcid.org/v3.0/${ORCID}/works`, {
      Accept: 'application/json',
    });
    const seen = new Set(works.map((w) => w.doi).filter(Boolean));
    for (const grp of orcidData.group || []) {
      const sum = grp['work-summary']?.[0];
      if (!sum) continue;
      const extIds = sum['external-ids']?.['external-id'] || [];
      const doiObj = extIds.find((e) => e['external-id-type'] === 'doi');
      const doi = doiObj ? normDoi(doiObj['external-id-value']) : '';
      if (doi && !seen.has(doi)) {
        seen.add(doi);
        works.push({
          title: sum.title?.title?.value || doi,
          doi,
          year: Number(sum['publication-date']?.year?.value) || null,
          journal: sum['journal-title']?.value || '',
          volume: '',
          issue: '',
          pages: '',
          authors: [],
          url: `https://doi.org/${doi}`,
        });
      }
    }
  } catch (err) {
    console.warn('ORCID supplemental fetch skipped:', err.message);
  }

  return works;
}

function zoteroBase() {
  const scope = ZOTERO_COLLECTION
    ? `${ZOTERO_TYPE}/${ZOTERO_ID}/collections/${ZOTERO_COLLECTION}`
    : `${ZOTERO_TYPE}/${ZOTERO_ID}`;
  return `https://api.zotero.org/${scope}`;
}

async function fetchZoteroItems() {
  const headers = { 'Zotero-API-Key': ZOTERO_KEY, 'Zotero-API-Version': '3' };
  const items = [];
  let start = 0;
  const limit = 100;
  while (true) {
    const batch = await fetchJson(`${zoteroBase()}/items/top?limit=${limit}&start=${start}`, headers);
    if (!batch.length) break;
    items.push(...batch);
    if (batch.length < limit) break;
    start += limit;
  }
  return items;
}

function matchLocalPdf(title, year, firstAuthorLast) {
  if (!existsSync(PDF_DIR)) return '';
  const files = readdirSync(PDF_DIR).filter((f) => f.toLowerCase().endsWith('.pdf'));
  const tKey = normTitle(title).split(' ').slice(0, 4).join(' ');
  const hit = files.find((f) => {
    const fl = f.toLowerCase();
    return (
      (!year || fl.includes(String(year))) &&
      (!firstAuthorLast || fl.startsWith(firstAuthorLast.toLowerCase())) &&
      tKey &&
      normTitle(fl).includes(tKey.split(' ')[0])
    );
  });
  return hit ? `/assets/pdfs/${hit}` : '';
}

function inferTopics(title, journal) {
  const blob = `${title} ${journal}`.toLowerCase();
  const rules = [
    ['Reptile Genomics', ['snake', 'python', 'boa', 'rattlesnake', 'lizard', 'anolis', 'squamate', 'reptile', 'chameleon', 'horned']],
    ['Sex Chromosomes', ['sex chromosome', 'w chromosome', 'xy ', 'dosage compensation', 'automixis', 'sex-biased']],
    ['Repeats & Structure', ['repeat', 'microsatellite', 'chromosome-level', 'chromosomal', 'karyotype', 'genome structure']],
    ['Adaptation & Convergence', ['adaptation', 'convergent', 'dwarf', 'plasticity', 'cold tolerance', 'selection', 'speciation', 'introgression']],
    ['Methods & Software', ['minotaur', 'thetamater', 'gppfst', 'epiradseq', 'targeted capture', 'composite measures', 'reference-guided']],
    ['Phylogenomics', ['phylogen', 'species tree', 'delimitation', 'demograph', 'postglacial', 'allopatric']],
    ['Venom & Immunity', ['venom', 'major histocompatibility', 'mhc', 'viral', 'virus', 'lactamase', 'schistosoma', 'bed bug', 'cimex']],
    ['Museum Genomics', ['museum', 'natural history']],
  ];
  const topics = rules.filter(([, kws]) => kws.some((k) => blob.includes(k))).map(([t]) => t);
  return topics.length ? topics.slice(0, 3) : ['Comparative Genomics'];
}

async function runDryRun() {
  const external = await fetchOrcidAndOpenAlex();
  const existing = existsSync(PUBS_FILE) ? JSON.parse(readFileSync(PUBS_FILE, 'utf8')) : [];
  const existingDois = new Set(existing.map((p) => normDoi(p.doi)).filter(Boolean));
  const existingTitles = new Set(existing.map((p) => normTitle(p.title)));

  const candidates = external.filter(
    (w) =>
      w.title &&
      (!w.doi || !existingDois.has(w.doi)) &&
      !existingTitles.has(normTitle(w.title))
  );

  console.log(`Found ${external.length} works on OpenAlex/ORCID.`);
  console.log(`Currently curated in publications.json: ${existing.length}.`);
  console.log(`Potential new works not yet in publications.json: ${candidates.length}`);
  for (const c of candidates.slice(0, 20)) {
    console.log(`  - [${c.year || '????'}] ${c.title} (${c.doi || 'no DOI'})`);
  }
}

async function runDiscover() {
  if (!ZOTERO_ID || !ZOTERO_KEY) {
    throw new Error('ZOTERO_LIBRARY_ID and ZOTERO_API_KEY are required for --discover');
  }
  const external = await fetchOrcidAndOpenAlex();
  const zoteroItems = await fetchZoteroItems();
  const zDois = new Set(zoteroItems.map((i) => normDoi(i.data?.DOI)).filter(Boolean));
  const zTitles = new Set(zoteroItems.map((i) => normTitle(i.data?.title)));

  const missing = external.filter(
    (w) => w.title && (!w.doi || !zDois.has(w.doi)) && !zTitles.has(normTitle(w.title))
  );
  if (!missing.length) {
    console.log('Zotero library is already up to date with ORCID/OpenAlex.');
    return;
  }

  const payload = missing.map((w) => ({
    itemType: 'journalArticle',
    title: w.title,
    creators: w.authors,
    publicationTitle: w.journal,
    volume: w.volume,
    issue: w.issue,
    pages: w.pages,
    date: w.year ? String(w.year) : '',
    DOI: w.doi,
    url: w.url,
    collections: ZOTERO_COLLECTION ? [ZOTERO_COLLECTION] : [],
    tags: [{ tag: 'auto-imported' }, { tag: 'needs-review' }],
    extra: 'Imported automatically from ORCID/OpenAlex. Verify metadata & attach renamed PDF.',
  }));

  const res = await fetch(`https://api.zotero.org/${ZOTERO_TYPE}/${ZOTERO_ID}/items`, {
    method: 'POST',
    headers: {
      'Zotero-API-Key': ZOTERO_KEY,
      'Zotero-API-Version': '3',
      'Content-Type': 'application/json',
    },
    body: JSON.stringify(payload),
  });
  if (!res.ok) throw new Error(`Zotero write failed: HTTP ${res.status} ${await res.text()}`);
  console.log(`Queued ${missing.length} new item(s) in Zotero tagged "auto-imported" & "needs-review".`);
}

async function runExport() {
  if (!ZOTERO_ID || !ZOTERO_KEY) {
    throw new Error('ZOTERO_LIBRARY_ID and ZOTERO_API_KEY are required for --export');
  }
  const items = await fetchZoteroItems();
  const pubs = items
    .filter((i) => !['attachment', 'note', 'annotation'].includes(i.data?.itemType))
    .map((i, idx) => {
      const d = i.data;
      const yearMatch = String(d.date || '').match(/(19|20)\d{2}/);
      const year = yearMatch ? Number(yearMatch[0]) : 0;
      const creators = (d.creators || []).filter((c) => c.creatorType === 'author');
      const authors = creators
        .map((c) => (c.lastName && c.firstName ? `${c.firstName} ${c.lastName}` : c.name || c.lastName || ''))
        .join(', ');
      const authorsHtml = authors.replace(/(Daren C\.? Card|Daren Card)/gi, '<strong>$1</strong>');
      const firstLast = creators[0]?.lastName || '';
      const firstAuthor = firstLast.toLowerCase().includes('card') || authors.toLowerCase().startsWith('blair w. perry');
      const doi = normDoi(d.DOI || '');
      const journal = d.publicationTitle || d.bookTitle || d.archive || '';
      const details = [d.volume && (d.issue ? `${d.volume}(${d.issue})` : d.volume), d.pages]
        .filter(Boolean)
        .join(': ');
      return {
        id: `${year}-${idx + 1}`,
        year,
        authors,
        authorsHtml,
        title: d.title || '',
        titleHtml: d.title || '',
        journal,
        details,
        doi,
        url: doi ? `https://doi.org/${doi}` : d.url || '',
        pdf: matchLocalPdf(d.title || '', year, firstLast),
        firstAuthor,
        topics: inferTopics(d.title || '', journal),
      };
    })
    .sort((a, b) => b.year - a.year || a.title.localeCompare(b.title));

  writeFileSync(PUBS_FILE, JSON.stringify(pubs, null, 2) + '\n', 'utf8');
  console.log(`Exported ${pubs.length} curated items from Zotero to ${PUBS_FILE}.`);
}

(MODE === 'discover' ? runDiscover() : MODE === 'export' ? runExport() : runDryRun()).catch((err) => {
  console.error(err);
  process.exit(1);
});
