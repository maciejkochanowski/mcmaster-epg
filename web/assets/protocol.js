/* mcmaster-epg protocol page: colour theme, contents, copy and print buttons.
   Stores nothing (no cookies, no local or session storage) and sends nothing. */
(function () {
  "use strict";

  const root = document.documentElement;

  // ------------------------------------------------------------ theme (not remembered)
  const THEME_LABELS = { auto: "Automatic", light: "Light", dark: "Dark" };
  const THEMES = ["auto", "light", "dark"];
  let theme = "auto";
  const toggle = document.getElementById("theme-toggle");
  const toggleText = document.getElementById("theme-toggle-text");
  if (toggle && toggleText) {
    toggle.hidden = false;
    toggle.addEventListener("click", function () {
      theme = THEMES[(THEMES.indexOf(theme) + 1) % THEMES.length];
      if (theme === "auto") root.removeAttribute("data-theme");
      else root.setAttribute("data-theme", theme);
      toggleText.textContent = THEME_LABELS[theme];
      toggle.setAttribute("aria-label", "Colour theme: " + THEME_LABELS[theme].toLowerCase());
    });
  }

  // ------------------------------------------------------------ print
  const printButton = document.getElementById("print-button");
  if (printButton) {
    printButton.hidden = false;
    printButton.addEventListener("click", function () { window.print(); });
  }
  let openedForPrint = [];
  window.addEventListener("beforeprint", function () {
    document.querySelectorAll("details:not([open])").forEach(function (d) {
      d.open = true;
      openedForPrint.push(d);
    });
  });
  window.addEventListener("afterprint", function () {
    openedForPrint.forEach(function (d) { d.open = false; });
    openedForPrint = [];
  });

  // ------------------------------------------------------------ copy buttons
  if (navigator.clipboard && window.isSecureContext) {
    document.querySelectorAll("button.copy[data-copy]").forEach(function (btn) {
      const source = document.getElementById(btn.getAttribute("data-copy"));
      if (!source) return;
      btn.hidden = false;
      const label = btn.textContent;
      btn.addEventListener("click", function () {
        navigator.clipboard.writeText(source.textContent).then(function () {
          btn.textContent = "Copied";
        }, function () {
          btn.textContent = "Copy failed";
        }).finally(function () {
          window.setTimeout(function () { btn.textContent = label; }, 1600);
        });
      });
    });
  }

  // ------------------------------------------------------------ contents
  const box = document.querySelector(".toc-box");
  const nav = document.querySelector(".p-toc");
  const wide = window.matchMedia("(min-width: 64rem)");
  function syncBox() {
    if (box) box.open = wide.matches;
  }
  if (box) {
    syncBox();
    wide.addEventListener("change", syncBox);
    box.addEventListener("toggle", function () {
      if (wide.matches && !box.open) box.open = true;
    });
    box.addEventListener("click", function (e) {
      const link = e.target.closest("a");
      if (link && !wide.matches) box.open = false;
    });
  }

  // Scroll-spy: the last heading above the top quarter of the window is current.
  const links = Array.prototype.slice.call(document.querySelectorAll(".toc a[href^='#']"));
  const targets = links.map(function (a) {
    return { link: a, el: document.getElementById(a.getAttribute("href").slice(1)) };
  }).filter(function (t) { return t.el; });
  let current = null;
  let pending = false;

  function update() {
    pending = false;
    const line = window.innerHeight * 0.25;
    let found = null;
    for (const t of targets) {
      if (t.el.getBoundingClientRect().top <= line) found = t;
      else break;
    }
    if (found === current) return;
    if (current) current.link.removeAttribute("aria-current");
    current = found;
    if (!current) return;
    current.link.setAttribute("aria-current", "true");
    if (nav && wide.matches) {
      const r = current.link.getBoundingClientRect();
      const n = nav.getBoundingClientRect();
      if (r.top < n.top + 40 || r.bottom > n.bottom - 40) {
        nav.scrollTop += r.top - n.top - n.height / 3;
      }
    }
  }

  function schedule() {
    if (!pending) {
      pending = true;
      window.requestAnimationFrame(update);
    }
  }

  if (targets.length) {
    window.addEventListener("scroll", schedule, { passive: true });
    window.addEventListener("resize", schedule);
    update();
  }
})();
