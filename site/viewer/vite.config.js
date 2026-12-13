import { defineConfig } from 'vite';
import preact from '@preact/preset-vite';

// relative base: dist/ works from any folder (artifact, file server); public/data/ is copied as is
export default defineConfig({
  base: './',
  plugins: [preact()],
  // source maps carry the full source (GPL: corresponding source travels with the build)
  build: { target: 'es2022', chunkSizeWarningLimit: 1500, sourcemap: true },
  server: { port: 5178 },
});
