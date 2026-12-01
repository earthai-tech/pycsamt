/* pyCSAMT — release-notes index filter (see _ext/release_index.py). */
(function () {
  "use strict";
  function init() {
    var box = document.querySelector(".pyc-rn");
    if (!box) return;
    var input = box.querySelector(".pyc-rn-filter");
    var items = Array.prototype.slice.call(box.querySelectorAll(".pyc-rn-list > li"));
    var empty = box.querySelector(".pyc-rn-empty");
    var count = box.querySelector(".pyc-rn-count");
    var total = items.length;
    if (!input) return;
    input.addEventListener("input", function () {
      var q = input.value.trim().toLowerCase();
      var shown = 0;
      items.forEach(function (li) {
        var hit = !q || li.getAttribute("data-search").indexOf(q) >= 0;
        li.hidden = !hit;
        if (hit) shown += 1;
      });
      if (empty) empty.hidden = shown > 0;
      if (count) {
        count.textContent = q
          ? shown + " of " + total + " earlier releases"
          : total + " earlier releases";
      }
    });
  }
  if (document.readyState === "loading") {
    document.addEventListener("DOMContentLoaded", init);
  } else {
    init();
  }
})();
