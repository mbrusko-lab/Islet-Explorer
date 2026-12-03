/* Historical releases keep their original data keys. Translate only the text presented to the reader. */
(function () {
  "use strict";
  const terms = [
      [/Peri regions? band/g, "Peri region"], [/peri regions? band/g, "peri region"],
      [/Peri band/g, "Peri region"], [/peri band/g, "peri region"], [/20 ?[µμ]m band/g, "20 µm peri region"],
      [/Peri-[Ii]slet band/g, "Peri region"], [/peri-islet band/g, "peri region"],
      [/Peri-[Ii]slet/g, "Peri"], [/peri-islet/g, "peri"], [/Intra-[Ii]slet/g, "Intra"], [/intra-islet/g, "intra"],
      [/Islet core/g, "Intra region"], [/islet core/g, "intra region"], [/CORES?/g, "INTRA"],
      [/Cores/g, "Intra regions"], [/cores/g, "intra regions"], [/Core/g, "Intra"], [/core/g, "intra"],
      [/RIMS?/g, "PERI"], [/Rims/g, "Peri regions"], [/rims/g, "peri regions"], [/Rim/g, "Peri"], [/rim/g, "peri"]
  ].map(function (pair) {
    return [new RegExp("(?<![\\p{L}\\p{N}])" + pair[0].source + "(?![\\p{L}\\p{N}])", "gu"), pair[1]];
  });
  function regionText(value) {
    if (!/core|rim|peri|intra-islet|20 ?[µμ]m band/i.test(value)) return value;
    return terms.reduce((text, pair) => text.replace(pair[0], pair[1]), value);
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
