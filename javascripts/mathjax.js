window.MathJax = {
  loader: {
    // \boldsymbol is not in the default TeX packages. Loading it up front
    // avoids the autoload race with the typeset below, which otherwise
    // leaves the command as literal red text.
    load: ["[tex]/boldsymbol"]
  },
  tex: {
    packages: {"[+]": ["boldsymbol"]},
    inlineMath: [["\\(", "\\)"]],
    displayMath: [["\\[", "\\]"]],
    processEscapes: true,
    processEnvironments: true
  },
  options: {
    ignoreHtmlClass: ".*|",
    processHtmlClass: "arithmatex"
  }
};

document$.subscribe(() => {
  const typeset = () => {
    MathJax.startup.output.clearCache()
    MathJax.typesetClear()
    MathJax.texReset()
    MathJax.typesetPromise()
  }
  // Wait until MathJax has finished starting. Calling typesetClear while the
  // first typeset is still loading an extension drops that extension's macros.
  if (MathJax.startup && MathJax.startup.promise) {
    MathJax.startup.promise.then(typeset)
  }
})
