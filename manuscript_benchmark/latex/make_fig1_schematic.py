#!/usr/bin/env python3
"""Generate publication-grade BiB Figure 1 schematic (SVG, single-file HTML, PNG, and vector PDF) for scRL2."""

from __future__ import annotations

import html
import subprocess
from pathlib import Path

HERE = Path(__file__).resolve().parent
FIG_DIR = HERE / "figures"
MAIN_FIG_DIR = HERE.parent / "figures"

# Cohesive Okabe-Ito / Nature-BiB colour system shared with make_figures.py:
#   Primary Navy   #1F4E79   | Teal/Emerald #009E73 (dark #0E7C61)
#   Vermilion/Rust #D55E00   | Amber/Ochre  #E69F00 (dark #A16207)
#   Sky Blue       #56B4E9   | Dark Text    #1E242B | Muted Slate #5A6577

SVG_CONTENT = """<?xml version="1.0" encoding="UTF-8"?>
<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1120 640" width="1120" height="640" font-family="Arial, Liberation Sans, Helvetica, sans-serif">
  <defs>
    <marker id="arr-navy" viewBox="0 0 10 10" refX="8.5" refY="5" markerWidth="6.5" markerHeight="6.5" orient="auto-start-reverse">
      <path d="M 0 1.5 L 9 5 L 0 8.5 z" fill="#1F4E79"/>
    </marker>
    <marker id="arr-teal" viewBox="0 0 10 10" refX="8.5" refY="5" markerWidth="6.5" markerHeight="6.5" orient="auto-start-reverse">
      <path d="M 0 1.5 L 9 5 L 0 8.5 z" fill="#0E7C61"/>
    </marker>
  </defs>

  <!-- Clean white background -->
  <rect x="0" y="0" width="1120" height="640" fill="#FFFFFF"/>

  <!-- ================= PANEL A: Lineage-traced inputs & snapshot design ================= -->
  <g id="panel-a">
    <text x="16" y="25" font-size="16" font-weight="700" fill="#1E242B">a</text>
    <text x="34" y="25" font-size="13" font-weight="700" fill="#1F4E79">Lineage-traced cohorts, 12,000-cell snapshots and shared inputs</text>
    <rect x="16" y="34" width="538" height="260" rx="8" fill="#F8FAFC" stroke="#CBD5E1" stroke-width="1.2"/>

    <!-- Sub-card: Clone trajectory cartoon -->
    <rect x="28" y="46" width="214" height="154" rx="6" fill="#FFFFFF" stroke="#94A3B8" stroke-width="1"/>
    <text x="135" y="63" font-size="10.5" font-weight="700" fill="#1F4E79" text-anchor="middle">Sampled clonal output target</text>

    <!-- Manifold background dots -->
    <g fill="#E2E8F0">
      <circle cx="52" cy="112" r="3"/><circle cx="62" cy="126" r="3"/><circle cx="70" cy="104" r="3"/>
      <circle cx="96" cy="108" r="3"/><circle cx="110" cy="118" r="3"/><circle cx="122" cy="102" r="3"/>
      <circle cx="145" cy="94" r="3"/><circle cx="148" cy="134" r="3"/><circle cx="164" cy="112" r="3"/>
    </g>

    <!-- Early progenitor clone (navy/sky) -->
    <circle cx="58" cy="116" r="5" fill="#1F4E79" stroke="#0F172A" stroke-width="1.1"/>
    <circle cx="68" cy="120" r="4" fill="#56B4E9" stroke="#1F4E79" stroke-width="1"/>
    <text x="64" y="142" font-size="8.8" font-weight="700" fill="#1F4E79" text-anchor="middle">Scored</text>
    <text x="64" y="152" font-size="8.8" fill="#5A6577" text-anchor="middle">early cells</text>

    <!-- Curved branching paths to Fate A (teal) and Fate B (vermilion) -->
    <path d="M 73 116 C 110 105, 138 86, 174 86" fill="none" stroke="#009E73" stroke-width="2" marker-end="url(#arr-teal)"/>
    <path d="M 73 121 C 110 128, 138 144, 174 144" fill="none" stroke="#D55E00" stroke-width="1.6" stroke-dasharray="4 2.5"/>

    <!-- Terminal Fate A cluster -->
    <circle cx="192" cy="84" r="4.5" fill="#009E73"/>
    <circle cx="204" cy="80" r="4.5" fill="#009E73"/>
    <circle cx="201" cy="92" r="4.5" fill="#009E73"/>
    <circle cx="214" cy="88" r="4.5" fill="#009E73"/>
    <text x="203" y="106" font-size="8.5" font-weight="700" fill="#0E7C61" text-anchor="middle">Fate A</text>

    <!-- Terminal Fate B cluster -->
    <circle cx="193" cy="142" r="4.5" fill="#D55E00"/>
    <circle cx="206" cy="146" r="4.5" fill="#D55E00"/>
    <text x="203" y="162" font-size="8.5" font-weight="700" fill="#B84A00" text-anchor="middle">Fate B</text>

    <!-- Held-out clone badge -->
    <rect x="36" y="172" width="198" height="20" rx="4" fill="#FEF9EC" stroke="#E69F00" stroke-width="0.9"/>
    <text x="135" y="185" font-size="8.8" font-weight="700" fill="#92400E" text-anchor="middle">1/4 clones held out · Brier skill vs abundance</text>

    <!-- Arrow to Cohort Inventory -->
    <line x1="242" y1="123" x2="262" y2="123" stroke="#1F4E79" stroke-width="1.5" marker-end="url(#arr-navy)"/>

    <!-- Cohort Stack (right half of Panel A) -->
    <g id="cohort-stack">
      <rect x="268" y="46" width="274" height="47" rx="5" fill="#EDF4FA" stroke="#1F4E79" stroke-width="1.1"/>
      <text x="278" y="61" font-size="9.8" font-weight="700" fill="#1F4E79">Tier 1 longitudinal (6 cohorts + 1 sorted)</text>
      <text x="278" y="74" font-size="8.7" fill="#1E242B">LARRY in vivo &amp; cytokine · CellTag LSK &amp; iEP · CREST ·</text>
      <text x="278" y="85" font-size="8.7" fill="#5A6577">Cord blood (5 passed reference check) · Watermelon (sorted)</text>

      <rect x="268" y="99" width="274" height="46" rx="5" fill="#FFFFFF" stroke="#64748B" stroke-width="1"/>
      <text x="278" y="114" font-size="9.8" font-weight="700" fill="#1F4E79">Tier 1b single-harvest clone-mates (5 cohorts)</text>
      <text x="278" y="127" font-size="8.7" fill="#1E242B">LT-HSC transplant · DARLIN · scGESTALT · TREX · iTracer</text>
      <text x="278" y="138" font-size="8.7" fill="#5A6577">Separate accuracy, calibration &amp; runtime evidence</text>

      <rect x="268" y="151" width="274" height="49" rx="5" fill="#EDF8F4" stroke="#009E73" stroke-width="1"/>
      <text x="278" y="166" font-size="9.8" font-weight="700" fill="#1F4E79">Tier 2 (4 non-clonal) + 2 clonal simulators</text>
      <text x="278" y="179" font-size="8.7" fill="#1E242B">Bone marrow · Pancreas · Lung · Blood ageing (stability)</text>
      <text x="278" y="191" font-size="8.7" fill="#0E7C61" font-weight="700">Wright–Fisher &amp; LineageSim (thinning vs propensity)</text>
    </g>

    <!-- Bottom Strip: Matched Inputs & Cap -->
    <rect x="28" y="210" width="514" height="74" rx="6" fill="#FFFFFF" stroke="#1F4E79" stroke-width="1.1"/>
    <text x="40" y="226" font-size="9.6" font-weight="700" fill="#1F4E79">Matched-input arm (capped at ≤12,000 cells; larger snapshots up to 65,075 cells checked)</text>
    <!-- 6 input pills -->
    <g font-size="8.8" font-weight="700" text-anchor="middle">
      <rect x="40" y="235" width="76" height="22" rx="4" fill="#EDF4FA" stroke="#8AB4D8"/><text x="78" y="249" fill="#1F4E79">2,000 HVGs</text>
      <rect x="122" y="235" width="58" height="22" rx="4" fill="#EDF4FA" stroke="#8AB4D8"/><text x="151" y="249" fill="#1F4E79">50 PCs</text>
      <rect x="186" y="235" width="76" height="22" rx="4" fill="#EDF4FA" stroke="#8AB4D8"/><text x="224" y="249" fill="#1F4E79">kNN graph</text>
      <rect x="268" y="235" width="84" height="22" rx="4" fill="#EDF4FA" stroke="#8AB4D8"/><text x="310" y="249" fill="#1F4E79">Pseudotime</text>
      <rect x="358" y="235" width="76" height="22" rx="4" fill="#EDF4FA" stroke="#8AB4D8"/><text x="396" y="249" fill="#1F4E79">2D/3D UMAP</text>
      <rect x="440" y="235" width="92" height="22" rx="4" fill="#F1F5F9" stroke="#94A3B8"/><text x="486" y="249" fill="#1E242B">Start &amp; end gates</text>
    </g>
    <text x="40" y="274" font-size="8.6" fill="#5A6577">Native preprocessing evaluated separately · Protocol locked on 2 development cohorts before scoring</text>
  </g>

  <!-- Arrow Panel A -> Panel B -->
  <line x1="554" y1="164" x2="572" y2="164" stroke="#1F4E79" stroke-width="1.8" marker-end="url(#arr-navy)"/>

  <!-- ================= PANEL B: Eleven methods & comparators ================= -->
  <g id="panel-b">
    <text x="578" y="25" font-size="16" font-weight="700" fill="#1E242B">b</text>
    <text x="596" y="25" font-size="13" font-weight="700" fill="#1F4E79">Eleven fate-probability methods and scoring comparators</text>
    <rect x="578" y="34" width="526" height="260" rx="8" fill="#F8FAFC" stroke="#CBD5E1" stroke-width="1.2"/>

    <!-- 4 Method Class Boxes (2x2 grid) -->
    <rect x="590" y="46" width="246" height="68" rx="6" fill="#EDF4FA" stroke="#1F4E79" stroke-width="1.1"/>
    <text x="600" y="62" font-size="9.8" font-weight="700" fill="#1F4E79">Graph absorption (snapshot)</text>
    <text x="600" y="76" font-size="9.2" font-weight="700" fill="#0F3557">CellRank 2 · Palantir · PBA</text>
    <text x="600" y="90" font-size="8.6" fill="#5A6577">Markov chain absorption into end gates</text>
    <text x="600" y="103" font-size="8.4" fill="#1F4E79" font-weight="700">Eligible: accuracy + claims 1, 2, 3</text>

    <rect x="846" y="46" width="246" height="68" rx="6" fill="#EDF4FA" stroke="#56B4E9" stroke-width="1.1"/>
    <text x="856" y="62" font-size="9.8" font-weight="700" fill="#1F4E79">Graph walks &amp; manifold grid (snapshot)</text>
    <text x="856" y="76" font-size="9.2" font-weight="700" fill="#0F3557">FateCompass · scRL (v2.0.0)</text>
    <text x="856" y="90" font-size="8.6" fill="#5A6577">Random walks / regular 2D grid MDP</text>
    <text x="856" y="103" font-size="8.4" fill="#1F4E79" font-weight="700">Eligible: accuracy + claims 2, 3</text>

    <rect x="590" y="122" width="246" height="68" rx="6" fill="#EDF8F4" stroke="#009E73" stroke-width="1.1"/>
    <text x="600" y="138" font-size="9.8" font-weight="700" fill="#1F4E79">Snapshot OT, classifier &amp; curves</text>
    <text x="600" y="152" font-size="9.2" font-weight="700" fill="#0E7C61">StationaryOT · STEMNET · Slingshot</text>
    <text x="600" y="166" font-size="8.6" fill="#5A6577">Stationary transport / elastic-net / curves</text>
    <text x="600" y="179" font-size="8.4" fill="#0E7C61" font-weight="700">Claims 1–3 (StatOT) · 2–3 (STEMNET) · Acc (Sling.)</text>

    <rect x="846" y="122" width="246" height="68" rx="6" fill="#FEF9EC" stroke="#E69F00" stroke-width="1.1"/>
    <text x="856" y="138" font-size="9.8" font-weight="700" fill="#1F4E79">Multi-time OT &amp; generative models</text>
    <text x="856" y="152" font-size="9.2" font-weight="700" fill="#92400E">moscot · Waddington-OT · PRESCIENT</text>
    <text x="856" y="166" font-size="8.6" fill="#5A6577">Use sampling times across longitudinal harvests</text>
    <text x="856" y="179" font-size="8.4" fill="#A16207" font-weight="700">Eligible: longitudinal accuracy &amp; calibration</text>

    <!-- Comparators Box -->
    <rect x="590" y="198" width="502" height="84" rx="6" fill="#FFFFFF" stroke="#64748B" stroke-width="1.1"/>
    <text x="602" y="214" font-size="9.8" font-weight="700" fill="#1F4E79">Reference comparators &amp; common-eight accuracy panel</text>
    <g font-size="8.7">
      <rect x="602" y="222" width="154" height="50" rx="4" fill="#F1F5F9" stroke="#94A3B8"/>
      <text x="679" y="236" font-weight="700" fill="#1E242B" text-anchor="middle">Abundance floor (skill = 0)</text>
      <text x="679" y="249" fill="#5A6577" text-anchor="middle">Terminal shares only;</text>
      <text x="679" y="261" fill="#5A6577" text-anchor="middle">requires no fate method</text>

      <rect x="764" y="222" width="154" height="50" rx="4" fill="#FEF9EC" stroke="#E69F00"/>
      <text x="841" y="236" font-weight="700" fill="#92400E" text-anchor="middle">Clone-mean constant</text>
      <text x="841" y="249" fill="#5A6577" text-anchor="middle">Mean clonal fate share;</text>
      <text x="841" y="261" fill="#5A6577" text-anchor="middle">weights clones equally</text>

      <rect x="926" y="222" width="154" height="50" rx="4" fill="#EDF8F4" stroke="#009E73"/>
      <text x="1003" y="236" font-weight="700" fill="#0E7C61" text-anchor="middle">Cross-fitted kNN ref.</text>
      <text x="1003" y="249" fill="#5A6577" text-anchor="middle">State-to-clone ceiling;</text>
      <text x="1003" y="261" fill="#5A6577" text-anchor="middle">eligibility gate (&gt;0)</text>
    </g>
  </g>

  <!-- Downward Connector Arrows to Panel C & D -->
  <line x1="495" y1="294" x2="495" y2="335" stroke="#1F4E79" stroke-width="1.6" marker-end="url(#arr-navy)"/>
  <line x1="1045" y1="294" x2="1045" y2="335" stroke="#1F4E79" stroke-width="1.6" marker-end="url(#arr-navy)"/>

  <!-- ================= PANEL C: Four evaluation axes & empirical verdicts ================= -->
  <g id="panel-c">
    <text x="16" y="328" font-size="16" font-weight="700" fill="#1E242B">c</text>
    <text x="34" y="328" font-size="13" font-weight="700" fill="#1F4E79">Four evaluation axes and empirical benchmark verdicts</text>
    <rect x="16" y="338" width="714" height="288" rx="8" fill="#F8FAFC" stroke="#CBD5E1" stroke-width="1.2"/>

    <!-- Card 1: Clonal accuracy & larger snapshots -->
    <rect x="28" y="350" width="166" height="264" rx="6" fill="#FFF5F0" stroke="#D55E00" stroke-width="1.2"/>
    <rect x="28" y="350" width="166" height="26" rx="6" fill="#C44B00"/>
    <rect x="28" y="366" width="166" height="10" fill="#C44B00"/>
    <text x="111" y="367" font-size="9.8" font-weight="700" fill="#FFFFFF" text-anchor="middle">1 · Clonal skill vs floor</text>
    <text x="111" y="394" font-size="18" font-weight="700" fill="#A63A00" text-anchor="middle">4 / 5 negative</text>
    <text x="111" y="408" font-size="8.6" fill="#7C2D12" text-anchor="middle">8-method median ≤12k cap</text>
    <line x1="40" y1="418" x2="182" y2="418" stroke="#F8D2BE" stroke-width="1"/>
    <g font-size="8.6" fill="#1E242B">
      <text x="38" y="434">• Cytokine: +0.014</text>
      <text x="45" y="446">[−0.055, +0.078]</text>
      <text x="38" y="462">• 11/52 beat abundance</text>
      <text x="38" y="476">• 6/52 beat clone constant</text>
      <text x="38" y="492" font-weight="700" fill="#A63A00">Larger snapshots (post hoc):</text>
      <text x="38" y="506">Missing methods cannot</text>
      <text x="38" y="518">reverse negative median on</text>
      <text x="38" y="532" font-weight="700" fill="#1F4E79">LSK (49k): ≤ −0.387</text>
      <text x="38" y="546" font-weight="700" fill="#1F4E79">CREST (48k): ≤ −1.466</text>
      <text x="38" y="560" font-weight="700" fill="#1F4E79">Cord blood (25k): ≤ −0.363</text>
      <text x="38" y="576" fill="#5A6577">95% ULs: −0.231, −1.322,</text>
      <text x="38" y="588" fill="#5A6577">−0.147 (2,000 resamples)</text>
      <text x="38" y="604" fill="#5A6577">Cytokine admits either sign</text>
    </g>

    <!-- Card 2: Embedding stability -->
    <rect x="202" y="350" width="166" height="264" rx="6" fill="#FFF5F0" stroke="#D55E00" stroke-width="1.2"/>
    <rect x="202" y="350" width="166" height="26" rx="6" fill="#C44B00"/>
    <rect x="202" y="366" width="166" height="10" fill="#C44B00"/>
    <text x="285" y="367" font-size="9.8" font-weight="700" fill="#FFFFFF" text-anchor="middle">2 · Embedding stability</text>
    <text x="285" y="394" font-size="18" font-weight="700" fill="#A63A00" text-anchor="middle">2.87× shift</text>
    <text x="285" y="408" font-size="8.6" fill="#7C2D12" text-anchor="middle">2D UMAP vs 50 PCs (6 studies)</text>
    <line x1="214" y1="418" x2="356" y2="418" stroke="#F8D2BE" stroke-width="1"/>
    <!-- Mini bar comparison graphic -->
    <rect x="224" y="432" width="42" height="16" rx="2" fill="#1F4E79"/>
    <text x="272" y="444" font-size="8.5" font-weight="700" fill="#1F4E79">50 PCs (1.0×)</text>
    <rect x="224" y="454" width="118" height="16" rx="2" fill="#D55E00"/>
    <text x="283" y="466" font-size="8.5" font-weight="700" fill="#FFFFFF" text-anchor="middle">2D UMAP (2.87×)</text>
    <g font-size="8.6" fill="#1E242B">
      <text x="212" y="489">• Equal-dataset ratio: 2.8×</text>
      <text x="212" y="503">• Holm P = 1.2 × 10⁻⁴ (7 sets)</text>
      <text x="212" y="517">• Study 95% CI: 2.11–3.90</text>
      <text x="212" y="531">• Omissions: 2.67× to 3.14×</text>
      <text x="212" y="547" font-weight="700" fill="#1F4E79">Tested under 90% draws:</text>
      <text x="212" y="561">CellRank, Palantir, PBA,</text>
      <text x="212" y="573">StationaryOT on shared</text>
      <text x="212" y="585">subsamples (3D UMAP</text>
      <text x="212" y="597">also unstable vs 50 PCs)</text>
    </g>

    <!-- Card 3: Abundance vs propensity -->
    <rect x="376" y="350" width="166" height="264" rx="6" fill="#FEF9EC" stroke="#E69F00" stroke-width="1.2"/>
    <rect x="376" y="350" width="166" height="26" rx="6" fill="#B45309"/>
    <rect x="376" y="366" width="166" height="10" fill="#B45309"/>
    <text x="459" y="367" font-size="9.8" font-weight="700" fill="#FFFFFF" text-anchor="middle">3 · Abundance vs propensity</text>
    <text x="459" y="394" font-size="18" font-weight="700" fill="#92400E" text-anchor="middle">0 / 6 passed</text>
    <text x="459" y="408" font-size="8.6" fill="#92400E" text-anchor="middle">both simulator criteria</text>
    <line x1="388" y1="418" x2="530" y2="418" stroke="#FDE68A" stroke-width="1"/>
    <!-- Mini 2x2 trade-off box -->
    <rect x="396" y="428" width="126" height="62" rx="4" fill="#FFFFFF" stroke="#E69F00" stroke-width="0.9"/>
    <rect x="397" y="429" width="44" height="30" fill="#D5F5EA"/>
    <text x="419" y="447" font-size="7.6" font-weight="700" fill="#0E7C61" text-anchor="middle">Target</text>
    <text x="480" y="447" font-size="7.8" fill="#5A6577" text-anchor="middle">High |R_B|</text>
    <text x="459" y="476" font-size="8.0" fill="#92400E" font-weight="700" text-anchor="middle">All 6 outside target zone</text>
    <g font-size="8.6" fill="#1E242B">
      <text x="386" y="508">• Thinning response |R_B|:</text>
      <text x="393" y="520">0.46–1.84 (WF) and</text>
      <text x="393" y="532">0.57–1.40 (LineageSim)</text>
      <text x="386" y="548">• Propensity response R_P:</text>
      <text x="393" y="560">true-state reader passes</text>
      <text x="393" y="572">(Holm P = 1.2 × 10⁻⁴)</text>
      <text x="386" y="590" font-weight="700" fill="#92400E">• Claim 2 (timing):</text>
      <text x="393" y="602">unresolved (7/30 sim seeds)</text>
    </g>

    <!-- Card 4: Clone-held-out calibration -->
    <rect x="550" y="350" width="168" height="264" rx="6" fill="#EDF8F4" stroke="#009E73" stroke-width="1.2"/>
    <rect x="550" y="350" width="168" height="26" rx="6" fill="#0E7C61"/>
    <rect x="550" y="366" width="168" height="10" fill="#0E7C61"/>
    <text x="634" y="367" font-size="9.8" font-weight="700" fill="#FFFFFF" text-anchor="middle">4 · Clone calibration</text>
    <text x="634" y="394" font-size="18" font-weight="700" fill="#0E7C61" text-anchor="middle">39 / 52 gain</text>
    <text x="634" y="408" font-size="8.6" fill="#0E7C61" text-anchor="middle">over clone-trained constant</text>
    <line x1="562" y1="418" x2="706" y2="418" stroke="#A7E8D4" stroke-width="1"/>
    <!-- Progress bar -->
    <rect x="568" y="432" width="132" height="14" rx="3" fill="#E2E8F0"/>
    <rect x="568" y="432" width="127" height="14" rx="3" fill="#009E73"/>
    <text x="634" y="442" font-size="8.2" font-weight="700" fill="#FFFFFF" text-anchor="middle">50/52 beat raw forecast</text>
    <rect x="568" y="452" width="132" height="14" rx="3" fill="#E2E8F0"/>
    <rect x="568" y="452" width="99" height="14" rx="3" fill="#1F4E79"/>
    <text x="618" y="462" font-size="8.2" font-weight="700" fill="#FFFFFF" text-anchor="middle">39/52 beat constant</text>
    <g font-size="8.6" fill="#1E242B">
      <text x="560" y="486">• 5-fold clone-held-out fit</text>
      <text x="560" y="500">• Linear mix w ∈ [0, 1] with</text>
      <text x="567" y="512">training-fold clone mean</text>
      <text x="560" y="528">• 33/52 gain on all 21 splits</text>
      <text x="560" y="542">• 40/52 beat mean-forecast</text>
      <text x="567" y="554">coverage control</text>
      <text x="560" y="572" font-weight="700" fill="#92400E">Scope boundary:</text>
      <text x="560" y="586">Within-cohort only; transfer</text>
      <text x="560" y="598">across labs remains untested</text>
    </g>
  </g>

  <!-- Arrow Panel C -> Panel D -->
  <line x1="730" y1="482" x2="748" y2="482" stroke="#0E7C61" stroke-width="1.8" marker-end="url(#arr-teal)"/>

  <!-- ================= PANEL D: Practitioner Protocol ================= -->
  <g id="panel-d">
    <text x="754" y="328" font-size="16" font-weight="700" fill="#1E242B">d</text>
    <text x="772" y="328" font-size="13" font-weight="700" fill="#1F4E79">Problem-solving protocol for users</text>
    <rect x="754" y="338" width="350" height="288" rx="8" fill="#EDF8F4" stroke="#009E73" stroke-width="1.3"/>

    <!-- Step 1 -->
    <rect x="768" y="352" width="322" height="54" rx="6" fill="#FFFFFF" stroke="#1F4E79" stroke-width="1.1"/>
    <circle cx="788" cy="379" r="12" fill="#1F4E79"/>
    <text x="788" y="383" font-size="11" font-weight="700" fill="#FFFFFF" text-anchor="middle">1</text>
    <text x="808" y="370" font-size="10.2" font-weight="700" fill="#1F4E79">Compute in PC / kNN graph space</text>
    <text x="808" y="384" font-size="8.8" fill="#1E242B">Avoid 2D UMAP coordinates for fate inference;</text>
    <text x="808" y="396" font-size="8.8" fill="#5A6577">2D UMAP increases subsampling shift 2.87-fold.</text>

    <line x1="929" y1="406" x2="929" y2="418" stroke="#0E7C61" stroke-width="1.4" marker-end="url(#arr-teal)"/>

    <!-- Step 2 -->
    <rect x="768" y="422" width="322" height="54" rx="6" fill="#FFFFFF" stroke="#1F4E79" stroke-width="1.1"/>
    <circle cx="788" cy="449" r="12" fill="#1F4E79"/>
    <text x="788" y="453" font-size="11" font-weight="700" fill="#FFFFFF" text-anchor="middle">2</text>
    <text x="808" y="440" font-size="10.2" font-weight="700" fill="#1F4E79">Anchor scores to terminal abundance</text>
    <text x="808" y="454" font-size="8.8" fill="#1E242B">Report noise-corrected Brier skill against both the</text>
    <text x="808" y="466" font-size="8.8" fill="#5A6577">abundance floor and an equal-clone constant.</text>

    <line x1="929" y1="476" x2="929" y2="488" stroke="#0E7C61" stroke-width="1.4" marker-end="url(#arr-teal)"/>

    <!-- Step 3 -->
    <rect x="768" y="492" width="322" height="54" rx="6" fill="#FFFFFF" stroke="#E69F00" stroke-width="1.1"/>
    <circle cx="788" cy="519" r="12" fill="#B45309"/>
    <text x="788" y="523" font-size="11" font-weight="700" fill="#FFFFFF" text-anchor="middle">3</text>
    <text x="808" y="510" font-size="10.2" font-weight="700" fill="#92400E">Do not conflate capture with propensity</text>
    <text x="808" y="524" font-size="8.8" fill="#1E242B">Record sorting/enrichment fractions; uncalibrated</text>
    <text x="808" y="536" font-size="8.8" fill="#5A6577">snapshot walks track terminal abundance shifts.</text>

    <line x1="929" y1="546" x2="929" y2="558" stroke="#0E7C61" stroke-width="1.4" marker-end="url(#arr-teal)"/>

    <!-- Step 4 -->
    <rect x="768" y="562" width="322" height="54" rx="6" fill="#FFFFFF" stroke="#009E73" stroke-width="1.1"/>
    <circle cx="788" cy="589" r="12" fill="#0E7C61"/>
    <text x="788" y="593" font-size="11" font-weight="700" fill="#FFFFFF" text-anchor="middle">4</text>
    <text x="808" y="580" font-size="10.2" font-weight="700" fill="#0E7C61">Calibrate with matched clones &amp; check scale</text>
    <text x="808" y="594" font-size="8.8" fill="#1E242B">Validate clone-held-out calibration locally and</text>
    <text x="808" y="606" font-size="8.8" fill="#5A6577">treat predictions beyond 12k cells as provisional.</text>
  </g>
</svg>
"""


def write_single_file_html(svg_text: str, out_html: Path) -> None:
    title = "Figure 1 — scRL2 Clonal Fate-Probability Benchmark Overview"
    caption = (
        "Figure 1. Study design, method taxonomy, empirical benchmark verdicts, and practitioner protocol. "
        "(a) Sixteen public datasets (Tier 1 longitudinal, Tier 1b single-harvest, Tier 2 non-clonal) plus two clonal "
        "simulators scored on snapshots capped at 12,000 cells (larger snapshots up to 65,075 cells checked in sensitivity "
        "analyses) with one quarter of clones held out and shared preprocessing inputs. (b) Eleven fate-probability methods "
        "across four algorithmic classes evaluated against the terminal-abundance floor, clone-mean constant, and cross-fitted "
        "kNN reference. (c) Empirical verdicts across the four evaluation axes: clonal skill, 2D UMAP vs 50-PC subsampling "
        "stability, thinning vs propensity response in simulation, and clone-held-out calibration. (d) Four-step protocol "
        "for single-cell fate-probability analyses."
    )
    svg_safe = svg_text.replace("</script>", "<\\/script>")
    doc = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8"/>
<meta name="viewport" content="width=device-width, initial-scale=1"/>
<title>{html.escape(title)}</title>
<style>
  body {{ margin: 0; padding: 24px; background: #F1F5F9; font-family: Arial, Helvetica, sans-serif; color: #1E242B; }}
  .card {{ max-width: 1180px; margin: 0 auto; background: #FFFFFF; border: 1px solid #CBD5E1; border-radius: 10px; padding: 20px 24px 22px; box-shadow: 0 2px 10px rgba(15,23,42,0.06); }}
  .bar {{ display: flex; justify-content: space-between; align-items: center; margin-bottom: 12px; gap: 12px; flex-wrap: wrap; }}
  .title {{ font-size: 16px; font-weight: 700; color: #1F4E79; }}
  .btn {{ background: #1F4E79; color: #FFFFFF; border: none; border-radius: 6px; padding: 7px 14px; font-size: 13px; cursor: pointer; }}
  .btn:hover {{ background: #2D6A9F; }}
  .stage {{ width: 100%; overflow-x: auto; border: 1px solid #E2E8F0; border-radius: 6px; background: #FFFFFF; }}
  .stage svg {{ display: block; width: 100%; height: auto; }}
  .caption {{ margin-top: 14px; font-size: 13px; line-height: 1.5; color: #334155; }}
</style>
</head>
<body>
<div class="card">
  <div class="bar">
    <div class="title">{html.escape(title)}</div>
    <button class="btn" id="dlBtn">Download Vector SVG</button>
  </div>
  <div class="stage" id="svgStage">
{svg_safe}
  </div>
  <p class="caption">{html.escape(caption)}</p>
</div>
<script>
document.getElementById('dlBtn').addEventListener('click', function () {{
  const svg = document.querySelector('#svgStage svg');
  const blob = new Blob([svg.outerHTML], {{ type: 'image/svg+xml;charset=utf-8' }});
  const a = document.createElement('a');
  a.href = URL.createObjectURL(blob);
  a.download = 'Fig1_schematic.svg';
  a.click();
  URL.revokeObjectURL(a.href);
}});
</script>
</body>
</html>
"""
    out_html.write_text(doc, encoding="utf-8")


def main() -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    MAIN_FIG_DIR.mkdir(parents=True, exist_ok=True)
    for out_dir in (FIG_DIR, MAIN_FIG_DIR):
        svg_path = out_dir / "Fig1_schematic.svg"
        html_path = out_dir / "Fig1_schematic.html"
        pdf_path = out_dir / "Fig1_schematic.pdf"
        png_path = out_dir / "Fig1_schematic.png"
        svg_path.write_text(SVG_CONTENT, encoding="utf-8")
        write_single_file_html(SVG_CONTENT, html_path)
        if out_dir == FIG_DIR:
            subprocess.run(
                ["inkscape", str(svg_path), "--export-type=pdf", f"--export-filename={pdf_path}"],
                check=True,
            )
            subprocess.run(
                ["inkscape", str(svg_path), "--export-type=png", "--export-dpi=300", f"--export-filename={png_path}"],
                check=True,
            )
        else:
            pdf_path.write_bytes((FIG_DIR / "Fig1_schematic.pdf").read_bytes())
            png_path.write_bytes((FIG_DIR / "Fig1_schematic.png").read_bytes())
    print(f"Generated Fig1_schematic in {FIG_DIR} and {MAIN_FIG_DIR}")


if __name__ == "__main__":
    main()
