/* Historical releases keep their original data keys. Translate only the text presented to the reader. */
(function () {
  "use strict";
  const terms = [
      [/Islet core/g, "Intra-islet"], [/islet core/g, "intra-islet"],
      [/Cluster core/g, "Intra-cluster"], [/cluster core/g, "intra-cluster"], [/CORES?/g, "INTRA"],
      [/Cores/g, "Intra regions"], [/cores/g, "intra regions"], [/Core/g, "Intra"], [/core/g, "intra"],
      [/RIMS?/g, "PERI"], [/Rims/g, "Peri regions"], [/rims/g, "peri regions"], [/Rim/g, "Peri"], [/rim/g, "peri"]
  ].map(function (pair) {
    return [new RegExp("(?<![\\p{L}\\p{N}])" + pair[0].source + "(?![\\p{L}\\p{N}])", "gu"), pair[1]];
  });
  function regionText(value) {
    if (!/core|rim|peri|20 ?[µμu]m band/i.test(value) || /^\s*(#\s*)?Source column:/.test(value)) return value;
    const text = terms.reduce((result, pair) => result.replace(pair[0], pair[1]), value);
    if (/^20 ?[µμu]m band$/.test(text)) return "peri (0–20 µm)";
    return text
      .replace(/^20 ?[µμu]m ([Pp]eri(?:-islet|-cluster)?)(?: region| band)?$/, "$1 (0–20 µm)")
      .replace(/^((?:[Ii]ntra\s*\+\s*)?[Pp]eri(?:-islet|-cluster)?)(?: regions? band| band| region)?( only)?$/, "$1 (0–20 µm)$2");
  }
  if (typeof module !== "undefined" && module.exports) module.exports = regionText;
  if (typeof document === "undefined") return;
  const attributes = ["aria-label", "title", "placeholder", "data-original-title"];
  function apply(node) {
    if (node.nodeType === Node.TEXT_NODE) {
      const el = node.parentElement;
      if (!el || el.closest("script,style,textarea,code,pre,[contenteditable=true]")) return;
      const original = node.nodeValue, display = regionText(original);
      if (display !== original) {
        if (el.tagName === "OPTION" && !el.hasAttribute("value")) el.value = el.value;
        node.nodeValue = display;
      }
      return;
    }
    if (node.nodeType !== Node.ELEMENT_NODE || node.matches("script,style,textarea,code,pre")) return;
    attributes.forEach(function (key) {
      if (!node.hasAttribute(key)) return;
      const original = node.getAttribute(key), display = regionText(original);
      if (original !== display) node.setAttribute(key, display);
    });
    for (const child of node.childNodes) apply(child);
  }
  document.addEventListener("DOMContentLoaded", function () {
    apply(document.body);
    new MutationObserver(function (items) {
      items.forEach(function (item) {
        if (item.type === "childList") for (const child of item.addedNodes) apply(child);
        else apply(item.target);
      });
    }).observe(document.body, {subtree: true, childList: true, characterData: true, attributes: true, attributeFilter: attributes});
  });
})();
