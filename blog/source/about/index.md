---
title: About Me
date: 2026-12-16T15:33:17+08:00
top_img: /figure/about-banner.jpg
aside: false
---

<style>
/* About page — styles are scoped to avoid affecting the rest of the blog. */
.about-page {
  --about-accent: #496b8a;
  --about-accent-soft: #edf3f7;
  --about-text: var(--font-color, #344054);
  --about-muted: var(--font-color, #667085);
  --about-border: var(--border-color, #e8edf2);
  --about-surface: var(--card-bg, #fff);
  max-width: 1120px;
  margin: 0 auto;
  color: var(--about-text);
}

.about-page,
.about-page * {
  box-sizing: border-box;
}

.about-page .about-layout {
  display: grid;
  grid-template-columns: minmax(250px, 0.82fr) minmax(0, 2fr);
  gap: 24px;
  align-items: start;
}

.about-page .about-column {
  display: grid;
  gap: 20px;
  min-width: 0;
}

.about-page .about-card {
  padding: 26px;
  margin: 0;
  background: var(--about-surface);
  border: 1px solid var(--about-border);
  border-radius: 12px;
  box-shadow: 0 4px 18px rgba(31, 45, 61, 0.045);
}

.about-page .about-profile {
  text-align: center;
  padding: 30px 24px 24px;
}

.about-page .author-avatar img {
  display: block;
  width: 140px;
  height: 140px;
  object-fit: cover;
  margin: 0 auto 16px;
  border: 4px solid var(--about-accent-soft);
  border-radius: 50%;
  transition: transform 0.35s ease, box-shadow 0.35s ease;
}

.about-page .author-avatar img:hover {
  transform: translateY(-3px);
  box-shadow: 0 8px 22px rgba(31, 45, 61, 0.12);
}

.about-page .profile-name {
  margin: 0 0 8px;
  font-size: 1.65rem;
  font-weight: 700;
  letter-spacing: 0.02em;
}

.about-page .profile-meta {
  color: var(--about-muted);
  font-size: 0.92rem;
  line-height: 1.9;
}

.about-page .profile-meta i {
  width: 18px;
  color: var(--about-accent);
}

.about-page .social-links {
  display: flex;
  justify-content: center;
  flex-wrap: wrap;
  gap: 18px;
  margin-top: 22px;
  padding-top: 18px;
  border-top: 1px solid var(--about-border);
}

.about-page .social-icon {
  display: inline-flex;
  align-items: center;
  justify-content: center;
  width: 36px;
  height: 36px;
  text-decoration: none;
  transition: transform 0.2s ease, opacity 0.2s ease;
}

.about-page .social-icon:hover {
  transform: translateY(-3px);
  opacity: 0.78;
}

.about-page .about-heading {
  display: flex;
  align-items: center;
  gap: 10px;
  margin: 0 0 18px;
  padding-bottom: 12px;
  border-bottom: 1px solid var(--about-border);
  font-size: 1.22rem;
  font-weight: 700;
  line-height: 1.4;
}

.about-page .about-heading i {
  color: var(--about-accent);
  font-size: 1.05em;
}

.about-page .about-card p {
  line-height: 1.85;
}

.about-page .about-list {
  margin: 0;
  padding-left: 1.25rem;
}

.about-page .about-list li {
  margin: 9px 0;
  padding-left: 3px;
  line-height: 1.65;
}

.about-page .skill-group {
  display: flex;
  flex-wrap: wrap;
  gap: 9px 7px;
  align-items: center;
}

.about-page .skill-group img {
  max-width: 100%;
  height: 21px;
}

.about-page .research-entry + .research-entry {
  margin-top: 24px;
  padding-top: 22px;
  border-top: 1px solid var(--about-border);
}

.about-page .research-entry h3 {
  margin: 0 0 8px;
  font-size: 1.08rem;
  font-weight: 700;
  line-height: 1.55;
}

.about-page .research-entry p {
  margin: 7px 0;
}

.about-page .research-entry ul {
  margin: 8px 0 0;
  padding-left: 1.25rem;
}

.about-page .research-entry li {
  margin: 6px 0;
  line-height: 1.7;
}

.about-page .role-line {
  color: var(--about-muted);
  font-size: 0.94rem;
}

.about-page .future-panel {
  display: flex;
  align-items: flex-start;
  gap: 18px;
  padding: 20px;
  background: var(--about-accent-soft);
  border-left: 3px solid var(--about-accent);
  border-radius: 8px;
  line-height: 1.8;
}

.about-page .future-panel > i {
  flex: 0 0 auto;
  margin-top: 3px;
  color: var(--about-accent);
}

.about-page .about-note {
  margin-top: 14px;
}

.about-page .about-quote {
  margin: 30px 0 12px;
  padding: 22px 16px 8px;
  border-top: 1px solid var(--about-border);
  text-align: center;
  color: var(--about-muted);
}

.about-page .about-quote p {
  margin: 0 0 8px;
  font-family: Georgia, "Times New Roman", serif;
  font-size: 1.08rem;
  font-style: italic;
}

.about-page .about-quote small {
  font-size: 0.88rem;
}

@media (max-width: 767px) {
  .about-page .about-layout {
    grid-template-columns: minmax(0, 1fr);
    gap: 18px;
  }

  .about-page .about-column {
    gap: 18px;
  }

  .about-page .about-card {
    padding: 22px;
  }

  .about-page .about-profile {
    padding: 26px 20px 22px;
  }
}

@media (prefers-reduced-motion: reduce) {
  .about-page *,
  .about-page *::before,
  .about-page *::after {
    scroll-behavior: auto !important;
    transition-duration: 0.01ms !important;
    animation-duration: 0.01ms !important;
  }
}
</style>

<div class="about-page">
  <div class="about-layout">

    <aside class="about-column about-sidebar">
      <section class="card-widget about-card about-profile">
        <div class="author-avatar">
          <img src="https://github.com/Louis-wemby/Louis-wemby.github.io/blob/main/blog/source/figure/about/avatar.jpg?raw=true" alt="Louis's avatar" />
        </div>

        <h2 class="profile-name">Louis</h2>
        <div class="profile-meta">
          <i class="fas fa-dna" aria-hidden="true"></i> Bioinformatics & Oncology<br>
          <i class="fas fa-university" aria-hidden="true"></i> The University of Hong Kong
        </div>

        <nav class="social-links" aria-label="Social links">
          <a class="social-icon" href="https://github.com/Louis-wemby" target="_blank" rel="noopener noreferrer" title="GitHub" aria-label="GitHub">
            <i class="fab fa-github fa-2x" style="color: #333;"></i>
          </a>
          <a class="social-icon" href="mailto:xiongyihan@connect.hku.hk" title="Email" aria-label="Email">
            <i class="fas fa-envelope fa-2x" style="color: #d44638;"></i>
          </a>
          <a class="social-icon" href="https://x.com/yihanlouisxiong" target="_blank" rel="noopener noreferrer" title="X (Twitter)" aria-label="X (Twitter)">
            <i class="fab fa-x-twitter fa-2x" style="color: #000;"></i>
          </a>
          <a class="social-icon" href="https://www.instagram.com/looouis21" target="_blank" rel="noopener noreferrer" title="Instagram" aria-label="Instagram">
            <i class="fab fa-instagram fa-2x" style="color: #E1306C;"></i>
          </a>
          <a class="social-icon" href="https://www.linkedin.com/in/louis-xiong" target="_blank" rel="noopener noreferrer" title="LinkedIn" aria-label="LinkedIn">
            <i class="fab fa-linkedin fa-2x" style="color: #0077B5;"></i>
          </a>
        </nav>
      </section>

      <section class="card-widget about-card">
        <h2 class="about-heading">👋 Hello, I'm Louis.</h2>
        {% note flat blue %}
        I got my Bachelor degree of Engineering from **Huazhong University of Science and Technology (HUST)** (major in **Bioinformatics**). I will commence my postgraduate study at LKS Faculty of Medicine, The University of Hong Kong, as an MPhil student.

        My passion lies in decoding the "Language of Life" through **computational approaches** and **single-cell analysis**. This blog serves as my digital garden where I cultivate knowledge, document workflows, and share slices of my life.
        {% endnote %}
      </section>

      <section class="card-widget about-card">
        <h2 class="about-heading"><i class="fas fa-bullseye" aria-hidden="true"></i> Research Focus</h2>
        <ul class="about-list">
          <li><b>Single-cell & Spatial Omics</b></li>
          <li><b>Comparative Genomics</b></li>
          <li><b>AI for Science (Biology)</b></li>
          <li><b>Mathematical Modeling</b></li>
        </ul>
        <div class="about-note">
          {% note flat cyan %}
          Please check my recent posts for details.
          {% endnote %}
        </div>
      </section>

      <section class="card-widget about-card">
        <h2 class="about-heading"><i class="fas fa-code" aria-hidden="true"></i> Tech Stack</h2>
        <div class="skill-group">
          <img src="https://img.shields.io/badge/Python-3776AB?style=flat-square&logo=python&logoColor=white" alt="Python">
          <img src="https://img.shields.io/badge/R-276DC3?style=flat-square&logo=r&logoColor=white" alt="R">
          <img src="https://img.shields.io/badge/Bash-4EAA25?style=flat-square&logo=gnu-bash&logoColor=white" alt="Bash">
          <img src="https://img.shields.io/badge/Linux-FCC624?style=flat-square&logo=linux&logoColor=black" alt="Linux">
          <img src="https://img.shields.io/badge/scRNA--seq-9966CC?style=flat-square" alt="scRNA-seq">
          <img src="https://img.shields.io/badge/Stereo--seq-FF4B4B?style=flat-square" alt="Stereo-seq">
          <img src="https://img.shields.io/badge/Machine_Learning-FFD700?style=flat-square&logo=scikit-learn&logoColor=black" alt="ML">
          <img src="https://img.shields.io/badge/Git%2FDocker-2496ED?style=flat-square&logo=docker&logoColor=white" alt="Git/Docker">
        </div>
      </section>
    </aside>

    <main class="about-column about-main">
      <section class="card-widget about-card">
        <h2 class="about-heading"><i class="fas fa-flask" aria-hidden="true"></i> Research Experience</h2>

        <article class="research-entry">
          <h3>🐦 Heterogeneity Between Bird Retinas (Ongoing)</h3>
          <p class="role-line"><b>Role:</b> Intern @ BGI & Graduation Thesis</p>
          <p>Investigating cellular heterogeneity in avian visual systems using spatial transcriptomics.</p>
          <ul>
            <li><b>Stereo-seq Analysis:</b> Processing high-resolution spatial transcriptomics data.</li>
            <li><b>Image Processing:</b> Implemented cell segmentation and registration algorithms.</li>
            <li><b>Network Analysis:</b> Constructing Cell-Cell Communication networks to understand unique pathways.</li>
          </ul>
        </article>

        <article class="research-entry">
          <h3>🧬 Genomic Evolution Analysis</h3>
          <p class="role-line"><b>Role:</b> Intern @ BGI</p>
          <p>Participated in a large-scale primate genome evolution project.</p>
          <ul>
            <li>Performed <b>variant filtering</b> and phylogenetic tree reconstruction.</li>
            <li>Handled TB-level genomic data on <b>Linux HPC clusters</b>.</li>
          </ul>
        </article>

        <article class="research-entry">
          <h3>🧫 Lactic Acid Bacteria Genomics</h3>
          <p>Explored the genomic features of multiple bacterial strains.</p>
          <ul>
            <li>Constructed <b>gene copy-number matrices</b>.</li>
            <li>Applied <b>Random Forest</b> models to identify phylogenetically informative marker genes.</li>
            <li>Analyzed correlation between genomic features and ANI-based distances.</li>
          </ul>
        </article>
      </section>

      <section class="card-widget about-card">
        <h2 class="about-heading"><i class="fas fa-graduation-cap" aria-hidden="true"></i> Looking Forward</h2>
        <div class="future-panel">
          <i class="fas fa-rocket fa-3x" aria-hidden="true"></i>
          <div>
            I will be conducting postgraduate research at HKU Med, working on cancer biology.
            <br>
            My goal is to leverage cutting-edge algorithms to solve complex biological puzzles.
          </div>
        </div>
      </section>
    </main>

  </div>

  <footer class="about-quote">
    <p>"Life is like a camera, focus on what is important."</p>
    <small>If you find this blog useful, that is my greatest meaningful reward.</small>
  </footer>
</div>
