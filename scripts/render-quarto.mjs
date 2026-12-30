import { execFileSync } from 'node:child_process';
import { existsSync, readdirSync } from 'node:fs';
import { join } from 'node:path';

const postsDir = join(process.cwd(), 'quarto', 'posts');

if (!existsSync(postsDir)) {
  console.log('No quarto/posts directory found — skipping.');
  process.exit(0);
}

const files = readdirSync(postsDir).filter(
  (f) => f.endsWith('.qmd') && !f.startsWith('_')
);

if (files.length === 0) {
  console.log('No publishable .qmd posts found (only templates/drafts starting with _). Skipping.');
  process.exit(0);
}

try {
  execFileSync('quarto', ['--version'], { stdio: 'ignore' });
} catch {
  console.error('Quarto CLI is not installed. Install it from https://quarto.org/ to render .qmd posts.');
  process.exit(1);
}

for (const file of files) {
  const fullPath = join(postsDir, file);
  console.log(`Rendering Quarto post: ${file}`);
  execFileSync('quarto', ['render', fullPath, '--to', 'gfm'], { stdio: 'inherit' });
}

console.log(`Rendered ${files.length} Quarto post(s) into src/content/blog/.`);
