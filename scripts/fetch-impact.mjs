import { writeFileSync, readFileSync, existsSync } from 'node:fs';
import { join } from 'node:path';

const ORCID = process.env.ORCID_ID || '0000-0002-1629-5726';
const EMAIL = process.env.OPENALEX_MAILTO || 'darencard.github.io@users.noreply.github.com';
const OUT_FILE = join(process.cwd(), 'src', 'data', 'impact.json');
const PUBS_FILE = join(process.cwd(), 'src', 'data', 'publications.json');

const COUNTRY_NAMES = {
  US: 'United States',
  GB: 'United Kingdom',
  AU: 'Australia',
  CA: 'Canada',
  NL: 'Netherlands',
  DE: 'Germany',
  FR: 'France',
  ES: 'Spain',
  CZ: 'Czechia',
  CH: 'Switzerland',
  SE: 'Sweden',
  NO: 'Norway',
  DK: 'Denmark',
  IT: 'Italy',
  BR: 'Brazil',
  MX: 'Mexico',
  CN: 'China',
  JP: 'Japan',
  KR: 'South Korea',
  NZ: 'New Zealand',
  IE: 'Ireland',
  BE: 'Belgium',
  AT: 'Austria',
  PT: 'Portugal',
  PL: 'Poland',
  FI: 'Finland',
  SG: 'Singapore',
  IL: 'Israel',
  ZA: 'South Africa',
  AR: 'Argentina',
  CO: 'Colombia',
  PR: 'Puerto Rico',
  CR: 'Costa Rica',
  PE: 'Peru',
};

function median(arr) {
  if (!arr.length) return 0;
  const s = [...arr].sort((a, b) => a - b);
  const mid = Math.floor(s.length / 2);
  return s.length % 2 ? s[mid] : (s[mid - 1] + s[mid]) / 2;
}

async function fetchJson(url, headers = {}) {
  const res = await fetch(url, {
    headers: { 'User-Agent': `darencard.net-sync/1.0 (mailto:${EMAIL})`, ...headers },
  });
  if (!res.ok) throw new Error(`HTTP ${res.status} for ${url}`);
  return res.json();
}

async function main() {
  const existing = existsSync(OUT_FILE) ? JSON.parse(readFileSync(OUT_FILE, 'utf8')) : {};
  const pubs = existsSync(PUBS_FILE) ? JSON.parse(readFileSync(PUBS_FILE, 'utf8')) : [];

  console.log(`Fetching OpenAlex author profile for ORCID ${ORCID}...`);
  const author = await fetchJson(`https://api.openalex.org/authors/https://orcid.org/${ORCID}`);
  const authorId = author.id.split('/').pop();

  let works = [];
  let worksFetched = false;
  try {
    let page = 1;
    while (page <= 10) {
      const data = await fetchJson(
        `https://api.openalex.org/works?filter=author.id:${authorId}&per-page=100&page=${page}`
      );
      if (!data.results?.length) break;
      works.push(...data.results);
      if (works.length >= (data.meta?.count || 0)) break;
      page++;
    }
    worksFetched = works.length > 0;
  } catch (err) {
    console.warn(`OpenAlex /works unavailable (${err.message}); using author profile + publications.json fallback.`);
  }

  const instMap = new Map();
  const countryMap = new Map();
  const journalMap = new Map();
  const citeList = [];
  const coauthorSet = new Set();

  if (worksFetched) {
    const validTypes = new Set(['article', 'review', 'book-chapter', 'preprint', 'letter', 'editorial']);
    const filteredWorks = works.filter((w) => !w.type || validTypes.has(w.type));

    for (const w of filteredWorks) {
      citeList.push(Number(w.cited_by_count || 0));
      const sourceName = w.primary_location?.source?.display_name;
      if (sourceName) journalMap.set(sourceName, (journalMap.get(sourceName) || 0) + 1);

      const workInsts = new Set();
      const workCountries = new Set();
      for (const auth of w.authorships || []) {
        const aId = auth.author?.id;
        if (aId && aId !== author.id) coauthorSet.add(aId);
        for (const inst of auth.institutions || []) {
          if (inst.display_name && !workInsts.has(inst.display_name)) {
            workInsts.add(inst.display_name);
            const entry = instMap.get(inst.display_name) || {
              name: inst.display_name,
              country: inst.country_code || '',
              count: 0,
            };
            entry.count += 1;
            instMap.set(inst.display_name, entry);
          }
          if (inst.country_code) workCountries.add(inst.country_code);
        }
        for (const cc of auth.countries || []) {
          if (cc) workCountries.add(cc);
        }
      }
      for (const cc of workCountries) {
        countryMap.set(cc, (countryMap.get(cc) || 0) + 1);
      }
    }
  } else {
    // Fallback journal counts from curated publications.json
    for (const p of pubs) {
      const j = (p.journal || '').trim();
      if (j) journalMap.set(j, (journalMap.get(j) || 0) + 1);
    }
    // Seed author's own career affiliations from OpenAlex author response
    for (const aff of author.affiliations || []) {
      const inst = aff.institution;
      if (inst?.display_name) {
        instMap.set(inst.display_name, {
          name: inst.display_name,
          country: inst.country_code || '',
          count: (aff.years || []).length || 1,
        });
        if (inst.country_code) {
          countryMap.set(inst.country_code, (countryMap.get(inst.country_code) || 0) + 1);
        }
      }
    }
  }

  // Merge OpenAlex citation counts by year with curated publication counts by year
  const curatedByYear = new Map();
  for (const p of pubs) {
    if (p.year) curatedByYear.set(p.year, (curatedByYear.get(p.year) || 0) + 1);
  }
  const byYear = (author.counts_by_year || [])
    .filter((r) => r.year >= 2013)
    .map((r) => ({
      year: r.year,
      citations: r.cited_by_count || 0,
      publications: curatedByYear.get(r.year) || r.works_count || 0,
      oaWorks: r.oa_works_count || 0,
    }))
    .sort((a, b) => a.year - b.year);

  const topInstitutions = worksFetched
    ? Array.from(instMap.values()).sort((a, b) => b.count - a.count).slice(0, 12)
    : existing.topInstitutions?.length
    ? existing.topInstitutions
    : Array.from(instMap.values()).sort((a, b) => b.count - a.count).slice(0, 12);

  const topCountries = worksFetched
    ? Array.from(countryMap.entries())
        .map(([code, count]) => ({ code, name: COUNTRY_NAMES[code] || code, count }))
        .sort((a, b) => b.count - a.count)
        .slice(0, 12)
    : existing.topCountries?.length
    ? existing.topCountries
    : Array.from(countryMap.entries())
        .map(([code, count]) => ({ code, name: COUNTRY_NAMES[code] || code, count }))
        .sort((a, b) => b.count - a.count);

  const topJournals = Array.from(journalMap.entries())
    .map(([name, count]) => ({ name, count }))
    .sort((a, b) => b.count - a.count)
    .slice(0, 10);

  const summary = {
    updatedAt: new Date().toISOString().slice(0, 10),
    source: worksFetched ? 'OpenAlex (author + works)' : 'OpenAlex (author profile) + curated publications.json',
    collaboratorDataLive: worksFetched,
    orcid: ORCID,
    openAlexId: authorId,
    googleScholarId: 'umOwsMAAAAAJ',
    metrics: {
      curatedPublications: pubs.length,
      firstAuthorPublications: pubs.filter((p) => p.firstAuthor).length,
      openAlexWorks: author.works_count || pubs.length,
      totalCitations: author.cited_by_count || 0,
      hIndex: author.summary_stats?.h_index ?? 0,
      i10Index: author.summary_stats?.i10_index ?? 0,
      meanCitations: pubs.length ? Number(((author.cited_by_count || 0) / pubs.length).toFixed(1)) : 0,
      medianCitations: worksFetched ? median(citeList) : existing.metrics?.medianCitations ?? null,
      twoYrMeanCitedness: author.summary_stats?.['2yr_mean_citedness']
        ? Number(author.summary_stats['2yr_mean_citedness'].toFixed(2))
        : null,
      uniqueCoauthors: worksFetched ? coauthorSet.size : existing.metrics?.uniqueCoauthors ?? null,
      uniqueInstitutions: worksFetched ? instMap.size : existing.metrics?.uniqueInstitutions ?? instMap.size,
      uniqueCountries: worksFetched ? countryMap.size : existing.metrics?.uniqueCountries ?? countryMap.size,
    },
    byYear,
    topInstitutions,
    topCountries,
    topJournals,
  };

  writeFileSync(OUT_FILE, JSON.stringify(summary, null, 2) + '\n', 'utf8');
  console.log(`Wrote ${OUT_FILE} (${summary.source})`);
  console.log(
    `  Citations: ${summary.metrics.totalCitations}, h-index: ${summary.metrics.hIndex}, i10: ${summary.metrics.i10Index}`
  );
}

main().catch((err) => {
  console.error(err);
  process.exit(1);
});
