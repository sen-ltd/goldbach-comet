import { defineConfig } from 'vite';

export default defineConfig({
  base: '/portfolio/goldbach-comet/',
  build: {
    outDir: 'dist',
    emptyOutDir: true,
  },
});
