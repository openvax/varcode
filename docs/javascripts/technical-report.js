// Progressive enhancement for the online Varcode Technical Report so it mirrors the
// academic PDF without altering docs/technical-report.md's markdown source.
(() => {
  const KICKER_RE = /^(Methods|Illustrated methods|Results|Discussion|Back matter|Supplementary Information|Appendix\s+[A-Z])$/i;
  const FIG_CAP_RE = /^(Figure\s+[A-Z]?\d+\.)\s*/;

  function openLightbox(img) {
    const overlay = document.createElement("div");
    overlay.className = "wp-lightbox";
    overlay.setAttribute("role", "dialog");
    overlay.setAttribute("aria-label", img.alt || "Enlarged figure");

    const inner = document.createElement("div");
    inner.className = "wp-lightbox-inner";
    const big = document.createElement("img");
    big.src = img.currentSrc || img.src;
    big.alt = img.alt || "";
    inner.appendChild(big);
    overlay.appendChild(inner);

    function close() {
      overlay.remove();
      document.removeEventListener("keydown", onKey);
    }
    function onKey(ev) {
      if (ev.key === "Escape") close();
    }
    overlay.addEventListener("click", close);
    document.addEventListener("keydown", onKey);
    document.body.appendChild(overlay);
  }

  function isSingleEmParagraph(el) {
    if (!el || el.tagName !== "P") return false;
    const meaningful = [...el.childNodes].filter(
      n => n.nodeType !== Node.TEXT_NODE || n.textContent.trim() !== ""
    );
    return meaningful.length === 1 && meaningful[0].tagName === "EM";
  }

  function isTechnicalReportPage(article) {
    if (location.pathname.includes("/technical-report")) return true;
    const h1 = article.querySelector("h1");
    return Boolean(h1 && h1.textContent.trim().startsWith("Varcode:"));
  }

  function enhance() {
    const article = document.querySelector("article.md-content__inner");
    if (!article) return;
    if (!isTechnicalReportPage(article)) {
      article.classList.remove("varcode-technical-report");
      return;
    }
    if (article.dataset.wpEnhanced === "true") return;
    article.dataset.wpEnhanced = "true";
    article.classList.add("varcode-technical-report");

    // 1. Technical Report title block: eyebrow + subtitle + authors + download meta bar
    const h1 = article.querySelector("h1");
    if (h1) {
      const eyebrow = document.createElement("p");
      eyebrow.className = "wp-eyebrow";
      eyebrow.textContent = "TECHNICAL REPORT  ·  METHODS & VALIDATION";
      h1.before(eyebrow);

      const p1 = h1.nextElementSibling;
      if (p1 && p1.tagName === "P") {
        p1.classList.add("wp-subtitle");
        let cursor = p1.nextElementSibling;
        while (cursor && cursor.tagName === "P") {
          if (/Download Technical Report PDF|Download PDF/i.test(cursor.textContent)) {
            cursor.classList.add("wp-meta-bar");
            break;
          }
          cursor = cursor.nextElementSibling;
        }
      }
    }

    // 2. Framed Abstract box
    const absH3 = article.querySelector("h3#abstract");
    if (absH3) {
      const box = document.createElement("section");
      box.className = "wp-abstract";
      absH3.before(box);
      box.appendChild(absH3);
      let cursor = box.nextElementSibling;
      while (cursor && cursor.tagName === "P") {
        const next = cursor.nextElementSibling;
        box.appendChild(cursor);
        cursor = next;
      }
    }

    // 3. Move italic section kickers (*Results*, *Methods*, *Appendix A*, etc.) above their <h2>
    for (const h2 of [...article.querySelectorAll("h2")]) {
      const nxt = h2.nextElementSibling;
      if (isSingleEmParagraph(nxt) && KICKER_RE.test(nxt.textContent.trim())) {
        const kicker = document.createElement("p");
        kicker.className = "wp-kicker";
        kicker.textContent = nxt.textContent.trim();
        h2.before(kicker);
        nxt.remove();
      }
    }

    // 4. Pair figure images + *Figure X.* captions into semantic <figure> with zoom lightbox
    for (const p of [...article.querySelectorAll("p")]) {
      const imgs = p.querySelectorAll("img");
      if (imgs.length !== 1 || p.textContent.trim() !== "") continue;
      const img = imgs[0];
      const capP = p.nextElementSibling;
      const fig = document.createElement("figure");
      fig.className = "wp-figure";

      const frame = document.createElement("div");
      frame.className = "wp-figure-frame";
      frame.title = "Click to zoom figure";
      frame.appendChild(img);
      frame.addEventListener("click", () => openLightbox(img));
      fig.appendChild(frame);

      if (isSingleEmParagraph(capP) && FIG_CAP_RE.test(capP.textContent.trim())) {
        const em = capP.querySelector("em");
        const caption = document.createElement("figcaption");
        const rawHtml = em.innerHTML.trim();
        const match = rawHtml.match(FIG_CAP_RE);
        if (match) {
          caption.innerHTML =
            '<strong class="wp-fig-label">' +
            match[1] +
            "</strong> " +
            rawHtml.slice(match[0].length);
        } else {
          caption.innerHTML = rawHtml;
        }
        fig.appendChild(caption);
        capP.remove();
      }

      p.replaceWith(fig);
    }

    // 5. Style numbered table captions (**Table X.** / **Table SX.** ...) and table footnotes directly around tables
    for (const tbl of article.querySelectorAll(".md-typeset__scrollwrap, table")) {
      const prev = tbl.previousElementSibling;
      if (prev && prev.tagName === "P" && /^Table\s+[A-Z]?\d+\./.test(prev.textContent.trim())) {
        prev.classList.add("wp-table-caption");
      }
      const nxt = tbl.nextElementSibling;
      if (isSingleEmParagraph(nxt)) {
        nxt.classList.add("wp-table-note");
      }
    }
  }

  if (typeof document$ !== "undefined") {
    document$.subscribe(enhance);
  } else if (document.readyState === "loading") {
    document.addEventListener("DOMContentLoaded", enhance);
  } else {
    enhance();
  }
})();
