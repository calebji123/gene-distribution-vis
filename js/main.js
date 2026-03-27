const CHROMOSOME_ORDER = [
  "1",
  "2",
  "3",
  "4",
  "5",
  "6",
  "7",
  "8",
  "9",
  "10",
  "11",
  "12",
  "13",
  "14",
  "15",
  "16",
  "17",
  "18",
  "19",
  "20",
  "21",
  "22",
  "X",
  "Y",
  "MT",
];

const CHROMOSOME_LENGTH_MB = {
  1: 248.956422,
  2: 242.193529,
  3: 198.295559,
  4: 190.214555,
  5: 181.538259,
  6: 170.805979,
  7: 159.345973,
  8: 145.138636,
  9: 138.394717,
  10: 133.797422,
  11: 135.086622,
  12: 133.275309,
  13: 114.364328,
  14: 107.043718,
  15: 101.991189,
  16: 90.338345,
  17: 83.257441,
  18: 80.373285,
  19: 58.617616,
  20: 64.444167,
  21: 46.709983,
  22: 50.818468,
  X: 156.040895,
  Y: 57.227415,
  MT: 0.016569,
};

const GO_ROOTS = ["GO:0008150", "GO:0003674", "GO:0005575"];

const FILES = {
  coordinates: "data/human_gene_coordinates.tsv",
  goAnnotations: "data/human_gene_go_annotations.tsv",
  goOntology: "data/go-basic.obo",
};

const margin = { top: 20, right: 24, bottom: 20, left: 52 };
const rowHeight = 26;
const chartHeight = CHROMOSOME_ORDER.length * rowHeight + margin.top + margin.bottom;
const SNAKE_DENSITY_WINDOW_MB = 0.6;
const SNAKE_DENSITY_STEP_MB = 0.1;
const GENE_TYPE_COLORS = {
  "Protein-coding": "#d94835",
  lncRNA: "#2f6db0",
  Pseudogene: "#7a64b0",
  Other: "#2c8f74",
};

const goSearch = d3.select("#go-search");
const goTree = d3.select("#go-tree");
const selectedGoEl = d3.select("#selected-go");
const resetButton = d3.select("#reset-btn");
const statsEl = d3.select("#stats");
const captionEl = d3.select("#vis-caption");
const geneTypeLegend = d3.select("#gene-type-legend");
const chartLoading = d3.select("#chart-loading");
const tooltip = d3
  .select("body")
  .append("div")
  .attr("class", "gene-tooltip")
  .style("opacity", 0);

let activeTermId = null;
let genes = [];
let controlsReady = false;
let isSearchInProgress = false;
let relevantTermIds = new Set();
let roots = [];
let visibleChildren = new Map();
let goTerms = new Map();
let genesByTerm = new Map();
let expandedNodes = new Set(GO_ROOTS);
let searchTerm = "";
const goSearchIndex = new Map();
let zoomChromosome = null;
let exitingChromosome = null;
let isZoomExitAnimating = false;
let pendingOtherGenesReveal = false;
let revealChromosome = null;
let pendingRevealTimer = null;
let pendingSnakeEntrance = false;
let entranceChromosome = null;
let pendingSnakeEntranceTimer = null;
let copyFeedbackTimer = null;

const chartWrap = d3.select("#chart");
const chartWidth = Math.max(760, chartWrap.node().getBoundingClientRect().width || 760);

const svg = chartWrap
  .append("svg")
  .attr("width", chartWidth)
  .attr("height", chartHeight)
  .attr("viewBox", `0 0 ${chartWidth} ${chartHeight}`)
  .attr("role", "img")
  .attr("aria-label", "Gene positions by chromosome");

const plotWidth = chartWidth - margin.left - margin.right;
const maxLengthMb = d3.max(Object.values(CHROMOSOME_LENGTH_MB));

const xScale = d3.scaleLinear().domain([0, maxLengthMb]).range([margin.left, margin.left + plotWidth]);
const yScale = d3
  .scaleBand()
  .domain(CHROMOSOME_ORDER)
  .range([margin.top, chartHeight - margin.bottom])
  .paddingInner(0.42);

const chromosomeLabels = svg
  .append("g")
  .selectAll("text")
  .data(CHROMOSOME_ORDER)
  .join("text")
  .attr("class", "chromosome-label")
  .attr("x", 8)
  .attr("y", (d) => yScale(d) + yScale.bandwidth() / 2 + 4)
  .text((d) => `Chr ${d}`)
  .on("click", (event, chromosome) => {
    if (isSearchInProgress) {
      return;
    }

    if (pendingSnakeEntranceTimer) {
      clearTimeout(pendingSnakeEntranceTimer);
      pendingSnakeEntranceTimer = null;
    }
    pendingSnakeEntrance = false;
    entranceChromosome = null;

    if (pendingRevealTimer) {
      clearTimeout(pendingRevealTimer);
      pendingRevealTimer = null;
    }
    pendingOtherGenesReveal = false;
    revealChromosome = null;

    if (zoomChromosome === chromosome) {
      exitingChromosome = chromosome;
      zoomChromosome = null;
    } else {
      if (!zoomChromosome) {
        pendingSnakeEntrance = true;
        entranceChromosome = chromosome;
      }
      exitingChromosome = null;
      zoomChromosome = chromosome;
    }
    render();
  });

const chromosomeLines = svg
  .append("g")
  .selectAll("line")
  .data(CHROMOSOME_ORDER)
  .join("line")
  .attr("class", "chromosome-line")
  .attr("x1", xScale(0))
  .attr("x2", (d) => Math.max(xScale(CHROMOSOME_LENGTH_MB[d]), xScale(2)))
  .attr("y1", (d) => yScale(d) + yScale.bandwidth() / 2)
  .attr("y2", (d) => yScale(d) + yScale.bandwidth() / 2);

const geneLayer = svg.append("g");
const snakeLayer = svg.append("g").attr("class", "snake-layer").style("display", "none");
const snakePath = snakeLayer.append("path").attr("class", "snake-path");
const snakeBendLayer = snakeLayer.append("g").attr("class", "snake-bend-layer");
const snakeLabelLayer = snakeLayer.append("g").attr("class", "snake-label-layer");
const snakeDensityLayer = snakeLayer.append("g").attr("class", "snake-density-layer");
const snakeGeneLayer = snakeLayer.append("g").attr("class", "snake-gene-layer");
const emptyNote = svg
  .append("text")
  .attr("class", "empty-note")
  .attr("x", margin.left + 6)
  .attr("y", margin.top + 16)
  .style("display", "none")
  .text("No genes found for this GO term.");

setControlsEnabled(false);
captionEl.text("Loading coordinates, GO annotations, and ontology...");
statsEl.html("<div>Loading data files...</div>");
renderGeneTypeLegend();

if (!goSearch.empty()) {
  goSearch.on("keydown", (event) => {
    if (event.key !== "Enter") {
      return;
    }

    event.preventDefault();
    const nextQuery = event.target.value.trim().toLowerCase();
    if (nextQuery === searchTerm) {
      return;
    }

    setSearchLoading(true);
    setTimeout(() => {
      searchTerm = nextQuery;
      renderGoTree();
      setSearchLoading(false);
    }, 0);
  });
}

resetButton.on("click", () => {
  if (pendingSnakeEntranceTimer) {
    clearTimeout(pendingSnakeEntranceTimer);
    pendingSnakeEntranceTimer = null;
  }
  pendingSnakeEntrance = false;
  entranceChromosome = null;

  if (pendingRevealTimer) {
    clearTimeout(pendingRevealTimer);
    pendingRevealTimer = null;
  }
  pendingOtherGenesReveal = false;
  revealChromosome = null;

  if (zoomChromosome) {
    exitingChromosome = zoomChromosome;
  }
  activeTermId = null;
  zoomChromosome = null;
  if (!goSearch.empty()) {
    goSearch.property("value", "");
  }
  searchTerm = "";
  renderGoTree();
  render();
});

init();

async function init() {
  try {
    const [coordinateRows, goRows, ontologyText] = await Promise.all([
      d3.tsv(FILES.coordinates),
      d3.tsv(FILES.goAnnotations),
      d3.text(FILES.goOntology),
    ]);

    goTerms = parseGoObo(ontologyText);
    const dataset = buildGeneDataset(coordinateRows, goRows, goTerms);
    genes = dataset.genes;

    if (!genes.length) {
      throw new Error("No GO-annotated genes were found in the loaded files.");
    }

    relevantTermIds = dataset.relevantTermIds;
    genesByTerm = buildGenesByTermIndex(genes, goTerms);
    const hierarchy = buildHierarchy(goTerms, relevantTermIds);
    roots = hierarchy.roots;
    visibleChildren = hierarchy.children;

    goSearchIndex.clear();
    goTerms.forEach((term, termId) => {
      const searchable = `${termId} ${term?.name || ""}`.toLowerCase();
      goSearchIndex.set(termId, searchable);
    });

    expandedNodes = new Set(roots.slice(0, 3));
    setControlsEnabled(true);
    renderGoTree();
    render();
  } catch (error) {
    captionEl.text("Could not load local data files");
    statsEl.html(
      "<div><strong>Load error:</strong> Confirm files in <code>data/</code> and run from a local server.</div>"
    );
    console.error("Data load failed", error);
  }
}

function parseGoObo(text) {
  const terms = new Map();
  let current = null;

  function commitTerm() {
    if (!current || !current.id || current.isObsolete) {
      return;
    }
    if (!current.parents) {
      current.parents = new Set();
    }
    terms.set(current.id, current);
  }

  const lines = text.split(/\r?\n/);
  for (const raw of lines) {
    const line = raw.trim();

    if (line === "[Term]") {
      commitTerm();
      current = { id: null, name: "", namespace: "", parents: new Set(), isObsolete: false };
      continue;
    }

    if (!current || !line || line.startsWith("[")) {
      continue;
    }

    if (line.startsWith("id:")) {
      current.id = line.slice(3).trim();
      continue;
    }

    if (line.startsWith("name:")) {
      current.name = line.slice(5).trim();
      continue;
    }

    if (line.startsWith("namespace:")) {
      current.namespace = line.slice(10).trim();
      continue;
    }

    if (line.startsWith("is_obsolete:")) {
      current.isObsolete = line.slice(12).trim() === "true";
      continue;
    }

    if (line.startsWith("is_a:")) {
      const parentId = line.slice(5).trim().split(" ")[0];
      if (parentId) {
        current.parents.add(parentId);
      }
      continue;
    }

    if (line.startsWith("relationship:")) {
      const parts = line.split(" ");
      if (parts[1] === "part_of" && parts[2]) {
        current.parents.add(parts[2]);
      }
    }
  }

  commitTerm();

  terms.forEach((term) => {
    term.children = new Set();
  });

  terms.forEach((term) => {
    term.parents.forEach((parentId) => {
      const parent = terms.get(parentId);
      if (parent) {
        parent.children.add(term.id);
      }
    });
  });

  return terms;
}

function categorizeGeneType(rawType) {
  const value = (rawType || "").toLowerCase();
  if (value === "protein_coding") {
    return "Protein-coding";
  }
  if (value.includes("lncrna")) {
    return "lncRNA";
  }
  if (value.includes("pseudogene")) {
    return "Pseudogene";
  }
  return "Other";
}

function renderGeneTypeLegend() {
  if (geneTypeLegend.empty()) {
    return;
  }

  const items = Object.keys(GENE_TYPE_COLORS);
  geneTypeLegend
    .selectAll("div.gene-type-legend-item")
    .data(items, (d) => d)
    .join((enter) => {
      const item = enter.append("div").attr("class", "gene-type-legend-item");
      item.append("span").attr("class", "gene-type-swatch");
      item.append("span");
      return item;
    })
    .each(function (d) {
      const item = d3.select(this);
      item.select(".gene-type-swatch").style("background-color", GENE_TYPE_COLORS[d]);
      item.select("span:last-child").text(d);
    });
}

function buildGeneDataset(coordinateRows, goRows, ontologyTerms) {
  const allowedChromosomes = new Set(CHROMOSOME_ORDER);

  const geneMap = new Map();
  coordinateRows.forEach((row) => {
    const chromosome = (row["Chromosome/scaffold name"] || "").trim();
    if (!allowedChromosomes.has(chromosome)) {
      return;
    }

    const geneId = (row["Gene stable ID"] || "").trim();
    if (!geneId) {
      return;
    }

    const startBp = Number(row["Gene start (bp)"]);
    if (!Number.isFinite(startBp)) {
      return;
    }

    const geneName = (row["Gene name"] || "").trim() || geneId;
    const geneType = (row["Gene type"] || "").trim();
    const geneTypeCategory = categorizeGeneType(geneType);
    geneMap.set(geneId, {
      geneId,
      gene: geneName,
      chromosome,
      positionMb: startBp / 1e6,
      geneType,
      geneTypeCategory,
      goIds: new Set(),
    });
  });

  const relevantTermIdsSet = new Set();
  goRows.forEach((row) => {
    const geneId = (row["Gene stable ID"] || "").trim();
    const termId =
      (row["GO term accession"] || row["GO term ID"] || row["GO ID"] || "").trim();
    const termName = (row["GO term name"] || "").trim();

    if (!geneId || !termId || !geneMap.has(geneId)) {
      return;
    }

    const gene = geneMap.get(geneId);
    gene.goIds.add(termId);
    relevantTermIdsSet.add(termId);

    if (!ontologyTerms.has(termId)) {
      ontologyTerms.set(termId, {
        id: termId,
        name: termName || termId,
        namespace: "",
        parents: new Set(),
        children: new Set(),
        isObsolete: false,
      });
    } else if (termName && !ontologyTerms.get(termId).name) {
      ontologyTerms.get(termId).name = termName;
    }
  });

  const genesWithGo = [...geneMap.values()]
    .filter((gene) => gene.goIds.size > 0)
    .map((gene) => ({ ...gene, goIds: [...gene.goIds] }))
    .sort((a, b) => {
      const chrCmp = CHROMOSOME_ORDER.indexOf(a.chromosome) - CHROMOSOME_ORDER.indexOf(b.chromosome);
      return chrCmp !== 0 ? chrCmp : a.positionMb - b.positionMb;
    });

  return {
    genes: genesWithGo,
    relevantTermIds: relevantTermIdsSet,
  };
}

function buildGenesByTermIndex(geneData, ontologyTerms) {
  const ancestorCache = new Map();
  const index = new Map();

  function getAncestors(termId) {
    if (ancestorCache.has(termId)) {
      return ancestorCache.get(termId);
    }

    const ancestors = new Set([termId]);
    const stack = [termId];

    while (stack.length) {
      const currentId = stack.pop();
      const current = ontologyTerms.get(currentId);
      if (!current) {
        continue;
      }

      current.parents.forEach((parentId) => {
        if (!ancestors.has(parentId)) {
          ancestors.add(parentId);
          stack.push(parentId);
        }
      });
    }

    ancestorCache.set(termId, ancestors);
    return ancestors;
  }

  geneData.forEach((gene) => {
    gene.goIds.forEach((termId) => {
      const ancestors = getAncestors(termId);
      ancestors.forEach((id) => {
        if (!index.has(id)) {
          index.set(id, new Set());
        }
        index.get(id).add(gene.geneId);
      });
    });
  });

  return index;
}

function buildHierarchy(ontologyTerms, startTermIds) {
  const included = new Set();
  const queue = [...startTermIds];

  while (queue.length) {
    const termId = queue.pop();
    if (included.has(termId)) {
      continue;
    }

    included.add(termId);
    const term = ontologyTerms.get(termId);
    if (!term) {
      continue;
    }

    term.parents.forEach((parentId) => {
      if (!included.has(parentId)) {
        queue.push(parentId);
      }
    });
  }

  const children = new Map();
  included.forEach((id) => children.set(id, []));

  included.forEach((id) => {
    const term = ontologyTerms.get(id);
    if (!term) {
      return;
    }
    term.children.forEach((childId) => {
      if (included.has(childId)) {
        children.get(id).push(childId);
      }
    });
    children.get(id).sort((a, b) => getTermLabel(a).localeCompare(getTermLabel(b)));
  });

  let treeRoots = GO_ROOTS.filter((id) => included.has(id));
  if (!treeRoots.length) {
    treeRoots = [...included].filter((id) => {
      const parents = ontologyTerms.get(id)?.parents || new Set();
      return [...parents].every((parentId) => !included.has(parentId));
    });
  }
  treeRoots.sort((a, b) => getTermLabel(a).localeCompare(getTermLabel(b)));

  return { roots: treeRoots, children };
}

function setControlsEnabled(enabled) {
  controlsReady = enabled;

  if (!goSearch.empty()) {
    goSearch.property("disabled", !enabled || isSearchInProgress);
  }
  resetButton.property("disabled", !enabled || isSearchInProgress);
}

function setSearchLoading(isLoading) {
  isSearchInProgress = isLoading;

  if (!chartLoading.empty()) {
    chartLoading.classed("visible", isLoading);
  }

  if (!goSearch.empty()) {
    goSearch.property("disabled", !controlsReady || isLoading);
  }
  resetButton.property("disabled", !controlsReady || isLoading);
}

function getTermLabel(termId) {
  const term = goTerms.get(termId);
  if (!term) {
    return termId;
  }
  return term.name ? `${term.name} (${termId})` : termId;
}

function isNodeVisible(termId) {
  if (!searchTerm) {
    return true;
  }
  const searchableText = goSearchIndex.get(termId) || "";
  return searchableText.includes(searchTerm);
}

function renderGoTree() {
  goTree.html("");

  if (!roots.length) {
    goTree.append("div").attr("class", "go-empty").text("No GO hierarchy found for this dataset.");
    return;
  }

  const visibleSet = new Set();
  if (searchTerm) {
    const markVisible = (termId) => {
      if (visibleSet.has(termId)) {
        return;
      }
      visibleSet.add(termId);
      const term = goTerms.get(termId);
      if (!term) {
        return;
      }
      term.parents.forEach((parentId) => {
        if (visibleChildren.has(parentId)) {
          markVisible(parentId);
          expandedNodes.add(parentId);
        }
      });
    };

    relevantTermIds.forEach((id) => {
      if (isNodeVisible(id)) {
        markVisible(id);
      }
    });
  }

  const renderedCount = { value: 0 };

  const addNode = (termId, depth) => {
    if (searchTerm && !visibleSet.has(termId)) {
      return;
    }

    renderedCount.value += 1;

    const childIds = (visibleChildren.get(termId) || []).filter((childId) => {
      if (!searchTerm) {
        return true;
      }
      return visibleSet.has(childId);
    });

    const expanded = expandedNodes.has(termId);
    const row = goTree.append("div").attr("class", "go-tree-row").style("padding-left", `${depth * 0.8}rem`);

    if (childIds.length) {
      row
        .append("button")
        .attr("type", "button")
        .attr("class", "go-toggle")
        .text(expanded ? "▾" : "▸")
        .on("click", () => {
          if (expandedNodes.has(termId)) {
            expandedNodes.delete(termId);
          } else {
            expandedNodes.add(termId);
          }
          renderGoTree();
        });
    } else {
      row.append("span").attr("class", "go-toggle-spacer").text(" ");
    }

    const count = genesByTerm.get(termId)?.size || 0;
    const label = goTerms.get(termId)?.name || termId;
    row
      .append("button")
      .attr("type", "button")
      .attr("class", `go-node-btn${activeTermId === termId ? " active" : ""}`)
      .html(`${label} <span class="go-term-count">${termId} | ${count.toLocaleString()}</span>`)
      .on("click", () => {
        activeTermId = termId;
        renderGoTree();
        render();
      });

    if (expanded) {
      childIds.forEach((childId) => addNode(childId, depth + 1));
    }
  };

  roots.forEach((rootId) => addNode(rootId, 0));

  if (!renderedCount.value) {
    goTree.append("div").attr("class", "go-empty").text("No GO terms match the current search.");
  }
}

function getSubset() {
  if (!activeTermId) {
    return genes;
  }

  const geneIds = genesByTerm.get(activeTermId);
  if (!geneIds) {
    return [];
  }
  return genes.filter((gene) => geneIds.has(gene.geneId));
}

function buildSnakePathData(left, right, top, bottom, lanes) {
  const laneCount = Math.max(2, lanes);
  const laneStep = (bottom - top) / (laneCount - 1);
  const parts = [`M ${left} ${top}`];
  const horizontalSegments = [];
  const bends = [];

  for (let lane = 0; lane < laneCount; lane += 1) {
    const y = top + lane * laneStep;
    const laneStartX = lane % 2 === 0 ? left : right;
    const laneEndX = lane % 2 === 0 ? right : left;
    horizontalSegments.push({ x1: laneStartX, x2: laneEndX, y, length: Math.abs(laneEndX - laneStartX) });
    parts.push(`L ${laneEndX} ${y}`);

    if (lane < laneCount - 1) {
      const nextY = top + (lane + 1) * laneStep;
      bends.push({ x: laneEndX, y1: y, y2: nextY });
      parts.push(`L ${laneEndX} ${nextY}`);
    }
  }

  return {
    path: parts.join(" "),
    horizontalSegments,
    bends,
    laneCount,
  };
}

function pickSnakeTickStep(lengthMb) {
  if (lengthMb >= 220) {
    return 25;
  }
  if (lengthMb >= 120) {
    return 10;
  }
  if (lengthMb >= 50) {
    return 5;
  }
  if (lengthMb >= 12) {
    return 2;
  }
  return 0.5;
}

function formatMbLabel(valueMb) {
  if (Math.abs(valueMb) < 1e-9) {
    return "0 Mb";
  }
  if (valueMb >= 10) {
    return `${Math.round(valueMb)} Mb`;
  }
  if (valueMb >= 1) {
    return `${valueMb.toFixed(1)} Mb`;
  }
  return `${valueMb.toFixed(3)} Mb`;
}

function computeSnakeDensitySeries(positionMbValues, chromosomeLengthMb) {
  const sorted = [...positionMbValues].sort((a, b) => a - b);
  const halfWindowMb = SNAKE_DENSITY_WINDOW_MB / 2;
  const points = [];

  let left = 0;
  let right = 0;
  const maxCenter = Math.max(chromosomeLengthMb, 0);

  for (let center = 0; center <= maxCenter + 1e-9; center += SNAKE_DENSITY_STEP_MB) {
    const lower = center - halfWindowMb;
    const upper = center + halfWindowMb;

    while (left < sorted.length && sorted[left] < lower) {
      left += 1;
    }
    while (right < sorted.length && sorted[right] <= upper) {
      right += 1;
    }

    points.push({ xMb: Math.min(center, chromosomeLengthMb), count: right - left });
  }

  if (!points.length || points[points.length - 1].xMb < chromosomeLengthMb) {
    const center = chromosomeLengthMb;
    const lower = center - halfWindowMb;
    const upper = center + halfWindowMb;

    while (left < sorted.length && sorted[left] < lower) {
      left += 1;
    }
    while (right < sorted.length && sorted[right] <= upper) {
      right += 1;
    }

    points.push({ xMb: chromosomeLengthMb, count: right - left });
  }

  return points;
}

function renderSnakeDensityPlot(chromosomeGenes, chromosomeLengthMb, pointOnSnakeForMb) {
  const positions = chromosomeGenes.map((gene) => gene.positionMb);
  const densityPoints = computeSnakeDensitySeries(positions, chromosomeLengthMb);
  const countsSorted = densityPoints.map((d) => d.count).sort((a, b) => a - b);
  const maxCount = d3.max(densityPoints, (d) => d.count) || 0;
  const refCount = Math.max(1, d3.quantileSorted(countsSorted, 0.95) || maxCount || 1);

  const amplitudePx = 14;
  const overflowHeadroom = 1.7;

  function densityOffset(d) {
    if (!d.count) {
      return 0;
    }

    const baseNorm = d.count / refCount;
    const overflowNorm = maxCount > refCount ? (d.count - refCount) / (maxCount - refCount) : 0;
    const scaled = d.count <= refCount ? Math.min(1, baseNorm) : 1 + Math.max(0, overflowNorm) * (overflowHeadroom - 1);

    return scaled * amplitudePx;
  }

  const snakeDensityPoints = densityPoints.map((d) => {
    const snakePoint = pointOnSnakeForMb(d.xMb);
    const offset = densityOffset(d);

    return {
      x: snakePoint.x,
      y0: snakePoint.y,
      y1: snakePoint.y - offset,
      segmentIndex: snakePoint.segmentIndex,
    };
  });

  const segmentedPoints = d3.groups(snakeDensityPoints, (d) => d.segmentIndex)
    .sort((a, b) => Number(a[0]) - Number(b[0]))
    .map(([segmentIndex, points]) => ({
      segmentIndex,
      points,
    }))
    .filter((segment) => segment.points.length > 1);

  const areaGenerator = d3
    .area()
    .x((d) => d.x)
    .y0((d) => d.y0)
    .y1((d) => d.y1)
    .curve(d3.curveCatmullRom.alpha(0.5));

  const lineGenerator = d3
    .line()
    .x((d) => d.x)
    .y((d) => d.y1)
    .curve(d3.curveCatmullRom.alpha(0.5));

  snakeDensityLayer.style("display", null);

  snakeDensityLayer
    .selectAll("path.snake-density-area")
    .data(segmentedPoints, (d) => d.segmentIndex)
    .join(
      (enter) => enter.append("path").attr("class", "snake-density-area").style("opacity", 0),
      (update) => update,
      (exit) => exit.remove()
    )
    .attr("d", (d) => areaGenerator(d.points))
    .transition()
    .duration(260)
    .ease(d3.easeCubicOut)
    .style("opacity", 0.22);

  snakeDensityLayer
    .selectAll("path.snake-density-line")
    .data(segmentedPoints, (d) => d.segmentIndex)
    .join(
      (enter) => enter.append("path").attr("class", "snake-density-line").style("opacity", 0),
      (update) => update,
      (exit) => exit.remove()
    )
    .attr("d", (d) => lineGenerator(d.points))
    .transition()
    .duration(300)
    .ease(d3.easeCubicOut)
    .style("opacity", 0.92);
}

async function copyTextToClipboard(text) {
  if (!text) {
    return false;
  }

  if (navigator.clipboard && window.isSecureContext) {
    try {
      await navigator.clipboard.writeText(text);
      return true;
    } catch (error) {
      // Fall back to legacy copy method.
    }
  }

  try {
    const tempInput = document.createElement("textarea");
    tempInput.value = text;
    tempInput.setAttribute("readonly", "");
    tempInput.style.position = "absolute";
    tempInput.style.left = "-9999px";
    document.body.appendChild(tempInput);
    tempInput.select();
    const copied = document.execCommand("copy");
    document.body.removeChild(tempInput);
    return copied;
  } catch (error) {
    return false;
  }
}

function showCopyStatus(message) {
  const previousCaption = captionEl.text();
  captionEl.text(message);

  if (copyFeedbackTimer) {
    clearTimeout(copyFeedbackTimer);
  }
  copyFeedbackTimer = setTimeout(() => {
    copyFeedbackTimer = null;
    render();
  }, 1100);
}

function handleGeneClick(event, geneDatum) {
  event.stopPropagation();
  copyTextToClipboard(geneDatum.gene).then((didCopy) => {
    showCopyStatus(
      didCopy
        ? `Copied gene name: ${geneDatum.gene}`
        : `Could not copy ${geneDatum.gene}. Clipboard access may be blocked.`
    );
  });
}

function renderSnakeView(chromosomeGenes) {
  const innerTop = margin.top + 6;
  const innerBottom = chartHeight - margin.bottom - 6;
  const snakeLeft = margin.left + 10;
  const snakeRight = chartWidth - margin.right - 10;
  const chromosomeLengthMb = CHROMOSOME_LENGTH_MB[zoomChromosome] || 1;
  const lengthRatio = Math.max(0.03, chromosomeLengthMb / maxLengthMb);
  const laneCount = Math.max(2, Math.round(2 + lengthRatio * 10));
  const snakeLayout = buildSnakePathData(snakeLeft, snakeRight, innerTop, innerBottom, laneCount);
  const horizontalTrackLength = snakeLayout.horizontalSegments.reduce((sum, segment) => sum + segment.length, 0);

  function pointOnSnakeForMb(positionMb) {
    const normalized = Math.max(0, Math.min(1, positionMb / chromosomeLengthMb));
    const targetDistance = normalized * horizontalTrackLength;
    let consumed = 0;

    for (const segment of snakeLayout.horizontalSegments) {
      const segmentEnd = consumed + segment.length;
      if (targetDistance <= segmentEnd) {
        const inSegment = targetDistance - consumed;
        const direction = segment.x2 >= segment.x1 ? 1 : -1;
        return {
          x: segment.x1 + direction * inSegment,
          y: segment.y,
          segmentIndex: snakeLayout.horizontalSegments.indexOf(segment),
        };
      }
      consumed = segmentEnd;
    }

    const lastSegment = snakeLayout.horizontalSegments[snakeLayout.horizontalSegments.length - 1];
    return {
      x: lastSegment.x2,
      y: lastSegment.y,
      segmentIndex: snakeLayout.horizontalSegments.length - 1,
    };
  }

  renderSnakeDensityPlot(chromosomeGenes, chromosomeLengthMb, pointOnSnakeForMb);

  snakePath
    .attr("d", snakeLayout.path)
    .attr("stroke-dasharray", null)
    .attr("stroke-dashoffset", null)
    .style("opacity", 0)
    .transition()
    .duration(450)
    .ease(d3.easeCubicOut)
    .style("opacity", 1);

  const bends = snakeBendLayer.selectAll("line").data(snakeLayout.bends, (d) => `${d.x}-${d.y1}`);
  bends
    .join(
      (enter) =>
        enter
          .append("line")
          .attr("class", "snake-bend-connector")
          .attr("y1", (d) => (d.y1 + d.y2) / 2)
          .attr("y2", (d) => (d.y1 + d.y2) / 2),
      (update) => update,
      (exit) => exit.remove()
    )
    .attr("x1", (d) => d.x)
    .attr("x2", (d) => d.x)
    .attr("y1", (d) => d.y1)
    .attr("y2", (d) => d.y2)
    .transition()
    .duration(300)
    .style("opacity", 1);

  const tickStep = pickSnakeTickStep(chromosomeLengthMb);
  const tickValues = d3.range(0, chromosomeLengthMb, tickStep);
  tickValues.push(chromosomeLengthMb);

  const snakeTicks = snakeLabelLayer
    .selectAll("g")
    .data(tickValues, (d) => d.toFixed(3));

  const tickJoin = snakeTicks
    .join(
      (enter) =>
        enter
          .append("g")
          .attr("class", "snake-tick")
          .style("opacity", 0),
      (update) => update,
      (exit) => exit.remove()
    );

  tickJoin
    .attr("transform", (d) => {
      const p = pointOnSnakeForMb(d);
      return `translate(${p.x},${p.y})`;
    })
    .transition()
    .duration(300)
    .style("opacity", 0.9);

  tickJoin
    .selectAll("line")
    .data((d) => [d])
    .join("line")
    .attr("class", "snake-tick-mark")
    .attr("x1", 0)
    .attr("y1", 1)
    .attr("x2", 0)
    .attr("y2", 8);

  tickJoin
    .selectAll("text")
    .data((d) => [d])
    .join("text")
    .attr("class", "snake-length-label")
    .attr("x", 4)
    .attr("y", 17)
    .text((d) => formatMbLabel(d));

  const baseY = yScale(zoomChromosome) + yScale.bandwidth() / 2;

  const snakeDots = snakeGeneLayer
    .selectAll("circle")
    .data(chromosomeGenes, (d) => `${d.geneId}-${d.positionMb}`)
    .join(
      (enter) =>
        enter
          .append("circle")
          .attr("class", "gene-dot snake-gene-dot")
          .attr("r", 4)
          .attr("cx", (d) => xScale(d.positionMb))
          .attr("cy", baseY)
          .style("opacity", 0.1)
          .call((enterSel) =>
            enterSel
              .transition()
              .duration(650)
              .ease(d3.easeCubicOut)
              .style("opacity", 0.9)
              .attr("cx", (d) => pointOnSnakeForMb(d.positionMb).x)
              .attr("cy", (d) => pointOnSnakeForMb(d.positionMb).y)
          ),
      (update) =>
        update.call((updateSel) =>
          updateSel
            .transition()
            .duration(550)
            .ease(d3.easeCubicInOut)
            .style("opacity", 0.9)
            .attr("r", 4)
            .attr("cx", (d) => pointOnSnakeForMb(d.positionMb).x)
            .attr("cy", (d) => pointOnSnakeForMb(d.positionMb).y)
        ),
      (exit) =>
        exit.call((exitSel) =>
          exitSel
            .transition()
            .duration(350)
            .ease(d3.easeQuadIn)
            .style("opacity", 0)
            .attr("r", 0)
            .remove()
        )
    )
    .attr("fill", (d) => GENE_TYPE_COLORS[d.geneTypeCategory] || GENE_TYPE_COLORS.Other)
    .on("mouseenter", (event, d) => {
      tooltip
        .style("opacity", 1)
        .html(
          `<strong>${d.gene}</strong><br/>Type: ${d.geneType || "n/a"}<br/>Chr ${d.chromosome}:${d.positionMb.toFixed(3)} Mb<br/>GO terms: ${d.goIds.length}`
        );
      positionTooltip(event);
    })
    .on("mousemove", (event) => {
      positionTooltip(event);
    })
    .on("mouseleave", () => {
      tooltip.style("opacity", 0);
    })
    .on("click", (event, d) => {
      handleGeneClick(event, d);
    });

  snakeDots.selectAll("title").remove();
  snakeDots
    .append("title")
    .text((d) => `${d.gene}\nType: ${d.geneType || "n/a"}\nChr ${d.chromosome}:${d.positionMb.toFixed(3)} Mb\nGO terms: ${d.goIds.length}`);
}

function animateSnakeExitToRows() {
  const exitDurationMs = 550;
  isZoomExitAnimating = true;
  const exitingGenes = snakeGeneLayer.selectAll("circle");
  let remaining = exitingGenes.size();

  if (!remaining) {
    const completedChromosome = exitingChromosome;
    snakeLayer.style("display", "none");
    snakeBendLayer.selectAll("line").remove();
    snakeLabelLayer.selectAll("g").remove();
    exitingChromosome = null;
    isZoomExitAnimating = false;
    pendingOtherGenesReveal = true;
    revealChromosome = completedChromosome;
    render();
    return;
  }

  snakePath
    .interrupt()
    .transition()
    .duration(260)
    .style("opacity", 0);

  snakeBendLayer
    .selectAll("line")
    .interrupt()
    .transition()
    .duration(260)
    .style("opacity", 0);

  snakeLabelLayer
    .selectAll("g")
    .interrupt()
    .transition()
    .duration(260)
    .style("opacity", 0);

  snakeDensityLayer
    .selectAll("path")
    .interrupt()
    .transition()
    .duration(240)
    .style("opacity", 0);

  exitingGenes
    .interrupt()
    .transition()
    .duration(exitDurationMs)
    .ease(d3.easeLinear)
    .attr("r", 2)
    .style("opacity", 0.35)
    .attr("cx", (d) => xScale(d.positionMb))
    .attr("cy", (d) => yScale(d.chromosome) + yScale.bandwidth() / 2)
    .on("end", () => {
      remaining -= 1;
      if (remaining > 0) {
        return;
      }

      const completedChromosome = exitingChromosome;
      snakeLayer.style("display", "none");
      snakeBendLayer.selectAll("line").remove();
      snakeLabelLayer.selectAll("g").remove();
      snakeDensityLayer.style("display", "none");
      snakeGeneLayer.selectAll("circle").remove();
      exitingChromosome = null;
      isZoomExitAnimating = false;
      pendingOtherGenesReveal = true;
      revealChromosome = completedChromosome;
      render();
    });
}

function updateStats(dataSubset) {
  const chromosomeCount = new Set(dataSubset.map((d) => d.chromosome)).size;

  statsEl.html(
    `<div><strong>Genes shown:</strong> ${dataSubset.length.toLocaleString()}</div>
     <div><strong>Chromosomes represented:</strong> ${chromosomeCount}</div>
     <div><strong>Total GO terms in browser:</strong> ${relevantTermIds.size.toLocaleString()}</div>
     <div><strong>Active GO filter:</strong> ${activeTermId ? getTermLabel(activeTermId) : "All GO terms"}</div>
     <div><strong>Focus:</strong> ${zoomChromosome ? `Chr ${zoomChromosome} zoom view` : "All chromosomes"}</div>`
  );
}

function renderMainGeneLayer(dataSubset, { animate = true } = {}) {
  const circles = geneLayer
    .selectAll("circle")
    .data(dataSubset, (d) => `${d.geneId}-${d.positionMb}`)
    .join(
      (enter) =>
        animate
          ? enter
              .append("circle")
              .attr("class", "gene-dot")
              .attr("r", 2)
              .attr("cx", (d) => xScale(d.positionMb))
              .attr("cy", (d) => yScale(d.chromosome) + yScale.bandwidth() / 2)
              .style("opacity", 0)
              .style("transform-origin", (d) => `${xScale(d.positionMb)}px ${yScale(d.chromosome) + yScale.bandwidth() / 2}px`)
              .call((enterSel) =>
                enterSel
                  .transition()
                  .duration(600)
                  .ease(d3.easeQuadOut)
                  .style("opacity", 0.84)
                  .attr("r", 2)
              )
          : enter
              .append("circle")
              .attr("class", "gene-dot")
              .attr("r", 2)
              .attr("cx", (d) => xScale(d.positionMb))
              .attr("cy", (d) => yScale(d.chromosome) + yScale.bandwidth() / 2)
              .style("opacity", 0.84),
      (update) =>
        animate
          ? update.call((updateSel) =>
              updateSel
                .transition()
                .duration(500)
                .ease(d3.easeCubicInOut)
                .attr("cx", (d) => xScale(d.positionMb))
                .attr("cy", (d) => yScale(d.chromosome) + yScale.bandwidth() / 2)
            )
          : update
              .interrupt()
              .attr("cx", (d) => xScale(d.positionMb))
              .attr("cy", (d) => yScale(d.chromosome) + yScale.bandwidth() / 2)
              .style("opacity", 0.84)
              .attr("r", 2),
      (exit) =>
        animate
          ? exit.call((exitSel) =>
              exitSel
                .transition()
                .duration(400)
                .ease(d3.easeQuadIn)
                .style("opacity", 0)
                .attr("r", 0)
                .remove()
            )
          : exit.remove()
    )
    .attr("fill", (d) => GENE_TYPE_COLORS[d.geneTypeCategory] || GENE_TYPE_COLORS.Other)
    .on("mouseenter", (event, d) => {
      tooltip
        .style("opacity", 1)
        .html(
          `<strong>${d.gene}</strong><br/>Type: ${d.geneType || "n/a"}<br/>Chr ${d.chromosome}:${d.positionMb.toFixed(3)} Mb<br/>GO terms: ${d.goIds.length}`
        );
      positionTooltip(event);
    })
    .on("mousemove", (event) => {
      positionTooltip(event);
    })
    .on("mouseleave", () => {
      tooltip.style("opacity", 0);
    })
    .on("click", (event, d) => {
      handleGeneClick(event, d);
    });

  circles.selectAll("title").remove();
  circles
    .append("title")
    .text((d) => `${d.gene}\nType: ${d.geneType || "n/a"}\nChr ${d.chromosome}:${d.positionMb.toFixed(3)} Mb\nGO terms: ${d.goIds.length}`);
}

function render() {
  const subset = getSubset();
  const activeLabel = activeTermId ? getTermLabel(activeTermId) : "All GO terms";

  selectedGoEl.text(`Selected: ${activeLabel}`);

  const baseCaption =
    activeTermId
      ? `Displaying genes in GO branch \"${goTerms.get(activeTermId)?.name || activeTermId}\"`
      : `Displaying GO-annotated genes across ${CHROMOSOME_ORDER.length} chromosomes`;

  captionEl.text(
    zoomChromosome
      ? `${baseCaption} | Zoomed to Chr ${zoomChromosome} (click the label again to reset)`
      : `${baseCaption} | Click a Chromosome to zoom in`
  );

  chromosomeLabels
    .classed("active", (d) => zoomChromosome === d)
    .classed("dimmed", false)
    .classed("hidden-in-zoom", (d) => Boolean(zoomChromosome && d !== zoomChromosome));
  chromosomeLines
    .classed("active", false)
    .classed("dimmed", false)
    .classed("hidden-in-zoom", Boolean(zoomChromosome));

  if (zoomChromosome) {
    exitingChromosome = null;
    pendingOtherGenesReveal = false;
    revealChromosome = null;

    if (pendingRevealTimer) {
      clearTimeout(pendingRevealTimer);
      pendingRevealTimer = null;
    }

    geneLayer.style("display", "none");
    snakeLayer.style("display", null);

    const chromosomeSubset = subset
      .filter((gene) => gene.chromosome === zoomChromosome)
      .sort((a, b) => a.positionMb - b.positionMb);

    if (pendingSnakeEntrance && entranceChromosome === zoomChromosome) {
      geneLayer.style("display", null);
      snakeLayer.style("display", "none");

      snakePath.interrupt().style("opacity", 0);
      snakeBendLayer.selectAll("line").interrupt().remove();
      snakeLabelLayer.selectAll("g").interrupt().remove();
      snakeGeneLayer.selectAll("circle").interrupt().remove();

      renderMainGeneLayer(chromosomeSubset, { animate: false });

      emptyNote
        .attr("x", margin.left + 10)
        .attr("y", margin.top + 2)
        .text(`No genes found on Chr ${zoomChromosome} for this GO term.`)
        .style("display", chromosomeSubset.length === 0 ? null : "none");

      updateStats(chromosomeSubset);

      if (!pendingSnakeEntranceTimer) {
        pendingSnakeEntranceTimer = setTimeout(() => {
          pendingSnakeEntranceTimer = null;
          pendingSnakeEntrance = false;
          entranceChromosome = null;
          render();
        }, 150);
      }

      return;
    }

    pendingSnakeEntrance = false;
    entranceChromosome = null;

    geneLayer.selectAll("circle").interrupt();
    renderSnakeView(chromosomeSubset);

    emptyNote
      .attr("x", margin.left + 10)
      .attr("y", margin.top + 2)
      .text(`No genes found on Chr ${zoomChromosome} for this GO term.`)
      .style("display", chromosomeSubset.length === 0 ? null : "none");

    updateStats(chromosomeSubset);
    return;
  }

  if (!isZoomExitAnimating && exitingChromosome && snakeGeneLayer.selectAll("circle").size() > 0) {
    geneLayer.style("display", "none");
    geneLayer.selectAll("circle").interrupt().remove();
    snakeLayer.style("display", null);
    emptyNote.style("display", "none");
    animateSnakeExitToRows();
    updateStats(subset);
    return;
  }

  if (isZoomExitAnimating) {
    geneLayer.style("display", "none");
    snakeLayer.style("display", null);
    emptyNote.style("display", "none");
    return;
  }

  if (pendingOtherGenesReveal && revealChromosome) {
    geneLayer.style("display", null);
    snakeLayer.style("display", "none");

    snakePath.interrupt().style("opacity", 0);
    snakeBendLayer.selectAll("line").interrupt().remove();
    snakeLabelLayer.selectAll("g").interrupt().remove();
    snakeDensityLayer.style("display", "none");
    snakeDensityLayer.selectAll("path").interrupt().remove();
    snakeGeneLayer.selectAll("circle").interrupt().remove();

    renderMainGeneLayer(subset.filter((gene) => gene.chromosome === revealChromosome), { animate: false });
    emptyNote.style("display", "none");
    updateStats(subset);

    if (!pendingRevealTimer) {
      pendingRevealTimer = setTimeout(() => {
        pendingRevealTimer = null;
        pendingOtherGenesReveal = false;
        revealChromosome = null;
        render();
      }, 150);
    }

    return;
  }

  geneLayer.style("display", null);
  snakeLayer.style("display", "none");

  snakePath.interrupt().style("opacity", 0);
  snakeBendLayer.selectAll("line").interrupt().remove();
  snakeLabelLayer.selectAll("g").interrupt().remove();
  snakeDensityLayer.style("display", "none");
  snakeDensityLayer.selectAll("path").interrupt().remove();
  snakeGeneLayer.selectAll("circle").interrupt().remove();
  renderMainGeneLayer(subset);

  emptyNote
    .attr("x", margin.left + 6)
    .attr("y", margin.top + 16)
    .style("display", subset.length === 0 ? null : "none");
  updateStats(subset);
}

function positionTooltip(event) {
  const offsetX = 12;
  const offsetY = 12;
  tooltip
    .style("left", `${event.pageX + offsetX}px`)
    .style("top", `${event.pageY + offsetY}px`);
}
