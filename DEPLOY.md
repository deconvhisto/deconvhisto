# Putting the DeconvHisto site online for free

The `docs/` folder is a complete static website: `index.html` (landing page), `app/index.html`
(the tool), `assets/` (logo) and `download/` (the Python package). It needs no server-side code,
so any free static host works. The steps below use GitHub Pages.

## GitHub Pages

1. Create a free account on github.com and a new **public** repository, for example `deconvhisto`.
2. Upload the whole content of this folder to the repository (drag and drop on the repository page,
   or `git push`).
3. In the repository, open **Settings > Pages**. Under "Build and deployment" choose
   "Deploy from a branch", branch `main`, folder `/docs`, and save.
4. After a minute or two the site is at `https://<your-user-name>.github.io/deconvhisto/`,
   and the app at `.../deconvhisto/app/`.

Any later change pushed to `docs/` goes online automatically. Menu names on GitHub may change over time.

## Other free hosts

Netlify and Cloudflare Pages both accept the `docs/` folder as it is (set it as the publish directory).
An institutional web server works too: copy the content of `docs/`.

## Before going public

- Choose a licence and add a `LICENSE` file.
- Check that the terms of the source data allow redistributing the three built-in reference matrices.
- Add authors, contact and, when available, the citation to `docs/index.html` (footer) and `README.md`.
- The logo files are in `docs/assets/`: `logo.svg` (dark text), `logo-dark.svg` (light text), `logo-mark.svg` (symbol only).
