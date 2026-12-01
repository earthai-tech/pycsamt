/* pyCSAMT — "Code in action" terminal player (home page).
 *
 * Each tab of the .pyc-code-panel tab-set holds several captioned
 * code-blocks. This script turns every tab into one terminal stage and
 * plays its examples like a person typing them, one after another:
 * a shell prompt names the example, the code is typed at a steady human
 * pace (indentation appears at once, short pauses at line ends), the
 * finished example rests, and the next one replaces it.
 *
 * Layout never moves while typing. Every character is in the page from
 * the first frame and typing only changes its colour, the caret is an
 * absolutely positioned overlay, and all stages share one height (the
 * tallest example of any tab), so neither the panel nor the page below
 * it can jump. Copy buttons always copy the complete code.
 *
 * Politeness: hovering or focusing the code shows it complete and pauses
 * the sequence; hidden browser tabs and off-screen panels do not play;
 * prefers-reduced-motion shows static code with manual example buttons.
 */
(function () {
  "use strict";

  var CHAR_MS = 26;        /* mean time per typed character */
  var LINE_PAUSE_MS = 170; /* extra pause after a line break */
  var PUNCT_PAUSE_MS = 45; /* extra pause after , ( ) = */
  var REST_MS = 4200;      /* pause on a finished example */
  var FIRST_DELAY = 600;   /* settle time before the first example */

  var reduceMotion =
    window.matchMedia &&
    window.matchMedia("(prefers-reduced-motion: reduce)").matches;

  /* Small deterministic jitter so the rhythm feels human but repeatable. */
  function jitter(k) {
    var x = Math.sin(k * 12.9898) * 43758.5453;
    return x - Math.floor(x); /* 0..1 */
  }

  /* Wrap every character of a <pre> in its own span, once. Syntax spans
   * keep their colours because the character spans sit inside them. */
  function splitChars(pre) {
    if (pre.__chars) return pre.__chars;
    var chars = [];
    var walker = document.createTreeWalker(pre, NodeFilter.SHOW_TEXT);
    var nodes = [];
    var node;
    while ((node = walker.nextNode())) nodes.push(node);
    nodes.forEach(function (textNode) {
      var text = textNode.nodeValue;
      var frag = document.createDocumentFragment();
      for (var i = 0; i < text.length; i++) {
        var span = document.createElement("span");
        span.className = "pyc-ch";
        span.textContent = text.charAt(i);
        frag.appendChild(span);
        chars.push(span);
      }
      textNode.parentNode.replaceChild(frag, textNode);
    });
    pre.__chars = chars;
    return chars;
  }

  function promptLine(label) {
    var line = document.createElement("div");
    line.className = "pyc-ca-prompt";
    line.innerHTML =
      '<span class="pyc-ca-env">(pycsamt)</span> ' +
      '<span class="pyc-ca-cwd">~/survey</span> ' +
      '<span class="pyc-ca-sym">❯</span> ' +
      '<span class="pyc-ca-cmd">python</span> ';
    var file = document.createElement("span");
    file.className = "pyc-ca-file";
    file.textContent = label;
    line.appendChild(file);
    return line;
  }

  function slug(label) {
    return (
      label.toLowerCase().replace(/[^a-z0-9]+/g, "_").replace(/^_|_$/g, "") +
      ".py"
    );
  }

  var stages = [];

  function buildTab(content) {
    var blocks = Array.prototype.slice.call(
      content.querySelectorAll("div.literal-block-wrapper")
    );
    if (!blocks.length) return;

    var bar = document.createElement("div");
    bar.className = "pyc-ca-bar";
    var dotsBox = document.createElement("span");
    dotsBox.className = "pyc-ca-dots";
    bar.appendChild(dotsBox);

    var stage = document.createElement("div");
    stage.className = "pyc-ca-stage";

    var labels = [];
    var dots = [];
    blocks.forEach(function (block, i) {
      var caption = block.querySelector(".code-block-caption");
      var label = "Example " + (i + 1);
      if (caption) {
        var clone = caption.cloneNode(true);
        Array.prototype.forEach.call(
          clone.querySelectorAll("a.headerlink"),
          function (a) { a.parentNode.removeChild(a); }
        );
        label = clone.textContent.trim();
        caption.style.display = "none";
      }
      labels.push(label);
      block.classList.add("pyc-ca-block");
      block.insertBefore(promptLine(slug(label)), block.firstChild);
      block.style.display = i === 0 ? "block" : "none";
      stage.appendChild(block);

      var dot = document.createElement("button");
      dot.type = "button";
      dot.className = "pyc-ca-dot";
      dot.textContent = label;
      dot.title = label;
      dot.addEventListener("click", function () {
        play(i, false);
      });
      dotsBox.appendChild(dot);
      dots.push(dot);
    });

    content.insertBefore(stage, content.firstChild);
    content.insertBefore(bar, stage);

    var caret = document.createElement("span");
    caret.className = "pyc-ca-caret";
    caret.setAttribute("aria-hidden", "true");
    stage.appendChild(caret);

    var current = 0;
    var raf = null;
    var restTimer = null;
    var hovered = false;
    var onScreen = false;
    var typing = false;

    function setDots() {
      dots.forEach(function (dot, k) {
        dot.classList.toggle("pyc-ca-dot-on", k === current);
      });
      bar.classList.toggle("pyc-ca-running", typing);
    }

    function showOnly(i) {
      current = ((i % blocks.length) + blocks.length) % blocks.length;
      blocks.forEach(function (block, k) {
        block.style.display = k === current ? "block" : "none";
      });
    }

    function revealAll(block) {
      var pre = block.querySelector("pre");
      if (pre && pre.__chars) {
        pre.__chars.forEach(function (c) { c.classList.remove("pyc-ch-off"); });
      }
      caret.style.opacity = "0";
    }

    /* Hide every character of a block (typing reveals them), so an
     * example is never seen complete before it is typed. */
    function hideBlock(block) {
      var pre = block.querySelector("pre");
      if (!pre) return;
      splitChars(pre).forEach(function (c) { c.classList.add("pyc-ch-off"); });
      caret.style.opacity = "0";
    }

    function stopAll() {
      if (raf) { window.cancelAnimationFrame(raf); raf = null; }
      if (restTimer) { window.clearTimeout(restTimer); restTimer = null; }
      typing = false;
    }

    function scheduleNext() {
      if (restTimer) window.clearTimeout(restTimer);
      if (reduceMotion) return;
      restTimer = window.setTimeout(function () {
        if (hovered || !onScreen || document.hidden) {
          scheduleNext();
          return;
        }
        play(current + 1, true);
      }, REST_MS);
    }

    /* Place the caret over character k (or just after the previous one
     * at a line end). Reads geometry only; never changes layout. */
    function placeCaret(chars, k) {
      var target = chars[k];
      var origin = stage.getBoundingClientRect();
      var r;
      var atEnd = !target || target.textContent === "\n";
      if (atEnd && k > 0) {
        var prev = chars[k - 1].getBoundingClientRect();
        r = { left: prev.right, top: prev.top, height: prev.height };
        if (chars[k - 1].textContent === "\n" && target) {
          r = target.getBoundingClientRect();
        }
      } else if (target) {
        r = target.getBoundingClientRect();
      } else {
        return;
      }
      caret.style.height = r.height + "px";
      caret.style.transform =
        "translate(" + (r.left - origin.left) + "px," +
        (r.top - origin.top) + "px)";
      caret.style.opacity = "1";
    }

    function play(i, animate) {
      stopAll();
      showOnly(i);
      var block = blocks[current];
      var pre = block.querySelector("pre");
      if (!pre) return;
      var chars = splitChars(pre);

      if (!animate || reduceMotion || document.hidden || !onScreen) {
        revealAll(block);
        setDots();
        scheduleNext();
        return;
      }

      chars.forEach(function (c) { c.classList.add("pyc-ch-off"); });
      typing = true;
      setDots();

      var k = 0;
      var due = 0;
      var last = null;
      placeCaret(chars, 0);

      function frame(now) {
        if (last === null) last = now;
        due -= now - last;
        last = now;
        while (due <= 0 && k < chars.length) {
          var ch = chars[k].textContent;
          chars[k].classList.remove("pyc-ch-off");
          k += 1;
          if (ch === "\n") {
            due += LINE_PAUSE_MS;
            /* indentation of the next line appears at once */
            while (k < chars.length && chars[k].textContent === " ") {
              chars[k].classList.remove("pyc-ch-off");
              k += 1;
            }
          } else {
            due += CHAR_MS * (0.6 + 0.8 * jitter(k));
            if (",()=".indexOf(ch) >= 0) due += PUNCT_PAUSE_MS;
          }
        }
        placeCaret(chars, k);
        if (k < chars.length) {
          raf = window.requestAnimationFrame(frame);
        } else {
          raf = null;
          typing = false;
          setDots();
          scheduleNext();
        }
      }
      raf = window.requestAnimationFrame(frame);
    }

    function settle() {
      if (typing) {
        stopAll();
        revealAll(blocks[current]);
        setDots();
      }
      if (restTimer) { window.clearTimeout(restTimer); restTimer = null; }
    }

    ["pointerenter", "focusin"].forEach(function (ev) {
      stage.addEventListener(ev, function () { hovered = true; settle(); });
    });
    ["pointerleave", "focusout"].forEach(function (ev) {
      stage.addEventListener(ev, function () {
        hovered = false;
        scheduleNext();
      });
    });
    document.addEventListener("visibilitychange", function () {
      if (document.hidden) settle();
      else scheduleNext();
    });

    if ("IntersectionObserver" in window) {
      new IntersectionObserver(function (entries) {
        var was = onScreen;
        onScreen = entries[0].isIntersecting;
        if (onScreen && !was) {
          window.setTimeout(function () {
            if (onScreen && !hovered && !document.hidden && !typing) {
              play(current, true);
            }
          }, FIRST_DELAY);
        } else if (!onScreen) {
          /* Leaving the tab or scrolling away resets the example, so it
           * is typed again (not shown complete) when it comes back. */
          stopAll();
          if (!reduceMotion) hideBlock(blocks[current]);
          setDots();
        }
      }, { threshold: 0.25 }).observe(content);
    } else {
      onScreen = true;
    }

    /* Start hidden: nothing is visible until it is typed. */
    if (!reduceMotion) blocks.forEach(hideBlock);

    setDots();
    stages.push({ content: content, stage: stage, blocks: blocks });

    /* Called when the user opens this tab: type at once, no delay, so
     * the code appears only as it is written. */
    function activate() {
      onScreen = true;
      if (!hovered && !document.hidden) play(current, true);
    }

    content._pycCa = {
      activate: activate,
      play: play,
      settle: settle,
      state: function () {
        return { current: current, typing: typing, label: labels[current] };
      },
    };
  }

  /* One height for every stage: the tallest example of any tab, measured
   * with each tab laid out off-screen, so switching tabs or examples never
   * changes the height of the panel. */
  function lockHeights() {
    var maxH = 0;
    stages.forEach(function (s) {
      var c = s.content;
      var saved = [c.style.display, c.style.visibility, c.style.position,
                   c.style.width];
      var width = c.parentNode ? c.parentNode.clientWidth : 0;
      c.style.visibility = "hidden";
      c.style.display = "block";
      if (!c.offsetWidth) {
        c.style.position = "absolute";
        c.style.width = width + "px";
      }
      s.blocks.forEach(function (block) {
        var prev = block.style.display;
        block.style.display = "block";
        maxH = Math.max(maxH, block.offsetHeight);
        block.style.display = prev;
      });
      c.style.display = saved[0];
      c.style.visibility = saved[1];
      c.style.position = saved[2];
      c.style.width = saved[3];
    });
    if (maxH) {
      stages.forEach(function (s) { s.stage.style.height = maxH + "px"; });
    }
  }

  function init() {
    var contents = document.querySelectorAll(
      ".pyc-code-panel .sd-tab-content"
    );
    Array.prototype.forEach.call(contents, buildTab);
    /* Tab switches start typing immediately in the opened tab. */
    var sets = document.querySelectorAll(".pyc-code-panel .sd-tab-set");
    Array.prototype.forEach.call(sets, function (set) {
      var inputs = set.querySelectorAll(":scope > input");
      var panes = set.querySelectorAll(":scope > .sd-tab-content");
      Array.prototype.forEach.call(inputs, function (inp, k) {
        inp.addEventListener("change", function () {
          var pane = panes[k];
          if (inp.checked && pane && pane._pycCa) pane._pycCa.activate();
        });
      });
    });
    var relock = function () {
      stages.forEach(function (s) { s.stage.style.height = ""; });
      lockHeights();
    };
    lockHeights();
    /* Web fonts change line heights; measure again once they are in. */
    if (document.fonts && document.fonts.ready) {
      document.fonts.ready.then(relock);
    }
    var resizeTimer = null;
    window.addEventListener("resize", function () {
      window.clearTimeout(resizeTimer);
      resizeTimer = window.setTimeout(relock, 150);
    });
  }

  if (document.readyState === "loading") {
    document.addEventListener("DOMContentLoaded", init);
  } else {
    init();
  }
})();
