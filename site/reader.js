"use strict";

const selector = document.querySelector("#page");
const previous = document.querySelector("#previous");
const next = document.querySelector("#next");
const pageImage = document.querySelector("#page-image");
const pageLink = document.querySelector("#page-link");
const status = document.querySelector("#page-status");

for (let number = 1; number <= manuscriptPages; number++) {
  selector.add(new Option(`Page ${number} of ${manuscriptPages}`, String(number)));
}

function displayPage() {
  const requested = /^#page-(\d+)$/.exec(location.hash);
  const page = requested ? Math.max(1, Math.min(manuscriptPages, Number(requested[1]))) : 1;
  selector.value = String(page);
  previous.disabled = page === 1;
  next.disabled = page === manuscriptPages;
  pageImage.src = `site/pages/${String(page).padStart(2, "0")}.png`;
  pageImage.alt = `Manuscript page ${page} of ${manuscriptPages}. Open this page in the original PDF.`;
  pageLink.href = `paper/Beyond-Energy-per-Spike.pdf#page=${page}`;
  status.textContent = `Manuscript page ${page} of ${manuscriptPages}`;
}

previous.addEventListener("click", () => { location.hash = `page-${Number(selector.value) - 1}`; });
next.addEventListener("click", () => { location.hash = `page-${Number(selector.value) + 1}`; });
selector.addEventListener("change", () => { location.hash = `page-${selector.value}`; });
window.addEventListener("hashchange", displayPage);
displayPage();
document.querySelector(".controls").hidden = false;
