// =====================================================
// REVEAL ON SCROLL
// =====================================================
const observer = new IntersectionObserver(
  (entries) => {
    entries.forEach((e) => {
      if (e.isIntersecting) e.target.classList.add("visible");
    });
  },
  { threshold: 0.15 },
);
document.querySelectorAll(".reveal").forEach((el) => observer.observe(el));

// =====================================================
// NAVBAR SHRINK ON SCROLL
// =====================================================
const nav = document.querySelector("nav");
window.addEventListener("scroll", () => {
  if (window.scrollY > 60) {
    nav.style.height = "56px";
    nav.style.boxShadow = "0 4px 30px rgba(0,0,0,0.3)";
  } else {
    nav.style.height = "68px";
    nav.style.boxShadow = "none";
  }
});

// =====================================================
// SMOOTH SCROLL FOR NAV LINKS
// =====================================================
document.querySelectorAll('a[href^="#"]').forEach((anchor) => {
  anchor.addEventListener("click", function (e) {
    e.preventDefault();
    const target = document.querySelector(this.getAttribute("href"));
    if (target) {
      target.scrollIntoView({ behavior: "smooth", block: "start" });
    }
  });
});

// =====================================================
// FALLBACK IMAGE FOR LOGO
// =====================================================
document.querySelectorAll("img").forEach((img) => {
  img.addEventListener("error", function () {
    this.style.display = "none";
    if (this.parentElement.classList.contains("nav-logo-ring")) {
      this.parentElement.innerHTML = "🐄";
      this.parentElement.style.fontSize = "1.5rem";
    }
    if (this.parentElement.classList.contains("hero-cow-img")) {
      this.parentElement.innerHTML = "🐄";
      this.parentElement.style.fontSize = "6rem";
    }
  });
});

console.log("✅ Industria Láctea - Index cargado correctamente");
