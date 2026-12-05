# Website (GitHub Pages)

The introduction page (`index.html`) and user guide (`user-guide.html`) of AmpliconFlow, by Afribiolink Scientific.
The release workflow (`.github/workflows/app-release.yml`) publishes this folder on GitHub Pages with the app under `app/`.

Logo and colours are in place: `assets/logo.png` (full logo), `assets/logo-mark.png` (the "A" mark, header),
`assets/favicon.png`; colours from the logo in `assets/site.css` (navy #002365, green #4dba19; a deeper green
#2b7d0d for text, because the logo green is too light for small text on white). All backgrounds are white.

Links point to https://github.com/afribiolinks/ampliconflow. To publish, set **Settings → Pages → Source**
to "GitHub Actions" in the repository; the site then appears at https://afribiolinks.github.io/ampliconflow/.

Preview locally: `python3 -m http.server -d website 8000` and open http://127.0.0.1:8000.
