import { defineConfig } from 'astro/config';
import sitemap from '@astrojs/sitemap';

export default defineConfig({
  site: 'https://darencard.net',
  trailingSlash: 'always',
  integrations: [
    sitemap({
      filter: (page) => !page.includes('/evol2021/') && !page.includes('/404'),
    }),
  ],
  redirects: {
    '/about/': '/',
    '/resume/': '/cv/',
    '/news/': '/blog/',
  },
  markdown: {
    shikiConfig: {
      themes: {
        light: 'github-light',
        dark: 'github-dark',
      },
      wrap: true,
    },
  },
});
