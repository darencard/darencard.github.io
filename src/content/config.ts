import { defineCollection, z } from 'astro:content';

const blog = defineCollection({
  type: 'content',
  schema: z.object({
    title: z.string(),
    date: z.coerce.date(),
    excerpt: z.string().optional().default(''),
    tags: z.array(z.string()).optional().default([]),
    sourceType: z.enum(['markdown', 'quarto']).optional().default('markdown'),
    legacySlug: z.string().optional(),
    draft: z.boolean().optional().default(false),
  }),
});

const events = defineCollection({
  type: 'content',
  schema: z.object({
    title: z.string(),
    date: z.coerce.date(),
    legacySlug: z.string().optional(),
  }),
});

export const collections = { blog, events };
