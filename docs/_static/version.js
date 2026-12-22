// Loads release.js, which puts phofo_sim's version beside its name in the header. docs/conf.py writes release.js at
// each build; this file stays the same from version to version, and so do the pages that link it.
(function () {
  const script = document.createElement("script");
  script.src = (document.documentElement.dataset.content_root || "") + "_static/release.js";
  document.head.appendChild(script);
})();
