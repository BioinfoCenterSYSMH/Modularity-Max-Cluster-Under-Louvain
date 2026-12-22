/* The page uses precomputed memberships from export.py. All selections are local. */
(() => {
  "use strict";
  const { points, parts, intervals, pivot, coverage, times } = MML_DATA;
  const id = key => document.getElementById(key);
  const zh = document.documentElement.lang === "zh-CN";
  const t = (en, cn) => zh ? cn : en;
  const integer = n => n.toLocaleString("en-US");
  const clusterCount = n => t(n + " clusters", n + " 群");
  const partAt = tick => intervals.find(row => row.start <= tick && tick <= row.end);
  const group = (p, index) => Number(parts[p].labels[index]);
  const moved = i => group("P6", i) !== group("P8", i);
  const inSeven = i => group("P6", i) === 7;
  const labels = [...new Set(points.map(pt => pt[2]))];
  const palette = ["#39834c", "#8655b4", "#58abc9", "#ce4561", "#a8bd43",
    "#d59d36", "#1767aa", "#98533b", "#ee691c"];
  const reference = {
    MPS3: "#a13284", APS: "#007b73", Sclerotome: "#8f6916", H7hESC: "#8655b4",
    D2_25somitomere: "#58abc9", DLL1PXM: "#39834c", cDM: "#a8bd43",
    LatM: "#d59d36", Earlysomite: "#ce4561"
  };
  const refColor = name => reference[name];
  const color = (p, i) => p === "ref" ? refColor(points[i][2]) : palette[group(p, i) - 1];
  const swatch = (fill, name, cls = "") =>
    '<span><i class="' + cls + '" style="background-color:' + fill + '"></i>' + name + '</span>';

  // Keep the current experiment in links and preserve it across the language switch.
  const url = new URL(location.href);
  const initial = new URLSearchParams(url.search);
  const lang = new URL(id("language").href);
  function syncLinks() {
    lang.search = url.search;
    lang.hash = location.hash;
    id("language").href = lang.href;
  }
  function save(key, value, fallback) {
    if (String(value) === String(fallback)) url.searchParams.delete(key);
    else url.searchParams.set(key, value);
    url.hash = location.hash;
    if (key === "code" && ["#python", "#r"].includes(url.hash)) url.hash = "#" + value;
    if (location.protocol !== "file:") history.replaceState(null, "", url);
    syncLinks();
  }
  window.addEventListener("hashchange", syncLinks);
  syncLinks();
  const state = {};
  function choices(container, key, fallback, change) {
    const buttons = Array.from(id(container).querySelectorAll("button"));
    function pick(value, user) {
      state[key] = value;
      for (const b of buttons) b.setAttribute("aria-pressed", b.dataset[key] === value);
      change(value);
      if (user) save(key, value, fallback);
    }
    for (const b of buttons) b.addEventListener("click", () => pick(b.dataset[key], true));
    const arg = initial.get(key);
    pick(buttons.some(b => b.dataset[key] === arg) ? arg : fallback, false);
  }

  // SVG coordinates are CSS pixels. All cell panels preserve the UMAP aspect ratio.
  const svg = (w, h, label, marks) =>
    `<svg class="chart" role="img" aria-label="${label}" viewBox="0 0 ${w} ${h}">${marks}</svg>`;
  const text = (x, y, s, anchor = "middle", cls = "") =>
    `<text x="${x}" y="${y}" class="${cls}" text-anchor="${anchor}">${s}</text>`;
  const line = (x, y, x2, y2, stroke = "#bbb", width = 1) =>
    `<line x1="${x}" y1="${y}" x2="${x2}" y2="${y2}" stroke="${stroke}" stroke-width="${width}"/>`;
  const rect = (x, y, w, h, fill) =>
    `<rect x="${x}" y="${y}" width="${w}" height="${h}" fill="${fill}"/>`;
  function drawMap(node, p, view) {
    const w = node.clientWidth;
    if (!w) return;
    const hero = view === "hero";
    const zoom = view === "zoom";
    const h = Math.min(hero ? 350 : 292, Math.round(w * (zoom ? 0.64 : 0.81)));
    const scale = Math.min((w - 22) / (zoom ? 5.8 : 29), (h - 22) / (zoom ? 4.15 : 23.2));
    const X = x => w/2 + (x - (zoom ? -6.93 : 2)) * scale;
    const Y = y => h/2 - (y - (zoom ? 5.15 : 0)) * scale;
    const show = i => view === "group" ? inSeven(i) : view === "moved" ? moved(i) : true;
    let faint = "", current = "", top = "";
    points.forEach(([u, v, ref], i) => {
      if (zoom && !inSeven(i)) return;
      const a = X(u).toFixed(2), b = Y(v).toFixed(2);
      const r = zoom ? Math.min(5, w / 77) : Math.max(2.2, Math.min(4.4, scale * .31));
      const active = show(i);
      const ink = active ? color(p, i) : "#d6d9de";
      const diamond = active && !hero && (p === "ref" ? ref === "MPS3" : group(p, i) === 9);
      const title = (p === "ref" ? "" : p + " · " + t("cluster ", "群 ") + group(p, i) + " · ") + ref;
      const shape = diamond
        ? `<rect x="${a-r*.88}" y="${b-r*.88}" width="${1.76*r}" height="${1.76*r}" transform="rotate(45 ${a} ${b})" fill="${ink}"><title>${title}</title></rect>`
        : `<circle cx="${a}" cy="${b}" r="${r}" fill="${ink}"><title>${title}</title></circle>`;
      if (!active) faint += shape;
      else if (diamond || i === pivot.index) top += shape;
      else current += shape;
    });
    let marks = '<g stroke="white" stroke-width=".5">' + faint + current + top + '</g>';
    if (zoom) {
      const [u,v] = points[pivot.index], x = X(u), y = Y(v);
      const lx = Math.max(8, x - 30), ly = h - 18;
      marks += `<circle cx="${x}" cy="${y}" r="9" fill="none" stroke="black" stroke-width="1.6"/>`;
      marks += line(x - 7, y + 6, lx, y + 26, "black") + line(lx, y + 26, lx, ly, "black");
      marks += line(lx, ly, lx + 16, ly, "black") + text(lx + 20, ly + 4, pivot.name, "start", "bold");
    } else if (hero) {
      marks += line(23,h-22,23,h-70,"black") + line(23,h-22,71,h-22,"black");
      marks += `<text transform="translate(15 ${h-22}) rotate(-90)">UMAP 2</text>`;
      marks += text(23,h-5,"UMAP 1","start");
      // Cluster numbers are local to a partition. Cluster 9 moves to a
      // different part of the embedding in P10–P12, so follow its centroid.
      if (parts[p].count === 9) {
        const cells = points.filter((_, i) => group(p,i) === 9);
        const x = X(cells.reduce((sum,c) => sum + c[0], 0) / cells.length);
        const y = Y(cells.reduce((sum,c) => sum + c[1], 0) / cells.length);
        const label = t("Cluster 9 · "+cells.length+" cells","第 9 群 · "+cells.length+" 个细胞");
        if (x < w/2) {
          const end = x + 4*scale;
          marks += line(x+5,y-2,end,y-6,"#444") + text(end+5,y-2,label,"start");
        } else {
          marks += line(x+3,y+6,x+2*scale,y+3*scale,"#444") + text(x+2*scale,y+3*scale+15,label);
        }
      }
    }
    const label = p === "ref" ? t("Nine reference classes", "九类参考注释") : p + " · " + clusterCount(parts[p].count);
    node.innerHTML = svg(w,h,(zoom ? t("Detail of 83 cells","83 个细胞的局部图") : "UMAP") + " · " + label,marks);
  }

  function path() {
    const tick = +id("resolution").value;
    const row = partAt(tick);
    const r = tick / 1000;
    const label = row.id + " · " + clusterCount(parts[row.id].count);
    id("hero-count").textContent = label;
    const a = +row.lower.toFixed(5), b = +row.upper.toFixed(5);
    id("hero-interval").textContent = "r = " + r + "　·　" + row.id + " " +
      t("interval", "区间") + " ≈ " + row.left + a + ", " + b + row.right;
    id("resolution").setAttribute("aria-valuetext", "r = " + r + ", " + label);
    for (const button of id("hero-presets").children)
      button.setAttribute("aria-pressed", +button.dataset.tick === tick);
    drawMap(id("hero-map"),row.id,"hero");
  }
  const requested = Number(initial.get("r"));
  if (initial.has("r") && requested >= 0 && requested <= 4.2)
    id("resolution").value = Math.round(requested * 1000);
  id("resolution").oninput = path;
  id("resolution").onchange = () => save("r", +id("resolution").value / 1000, 2.9);
  for (const b of id("hero-presets").children) b.onclick = () => {
    id("resolution").value = b.dataset.tick;
    path();
    id("resolution").onchange();
  };

  function grid() {
    const step = +state.step;
    const samples = [];
    const hits = [0,0,0,0,0,0];
    for (let j = id("include-zero").checked ? 0 : step; j <= 1000; j += step) {
      samples.push(j);
      hits[Number(partAt(j).id.slice(1)) - 1]++;
    }
    const found = hits.filter(Boolean).length;
    id("grid-result").textContent = t(
      `${integer(samples.length)} samples recover ${found} of 6 clusterings`,
      `取 ${integer(samples.length)} 个点，找到 ${found} 种分群，共 6 种`);
    const w = id("grid-plot").clientWidth;
    const lo = 12, hi = w - 12;
    let g = '<defs><pattern id="stripe" width="6" height="6" patternUnits="userSpaceOnUse">' +
      rect(0,0,6,6,"#f6f6f6") + '<path d="M-1 1L1 -1 M0 6L6 0 M5 7L7 5" fill="none" stroke="#aaa"/></pattern></defs>';
    g += text(lo,21,t("Resolution r","分辨率 r"),"start");
    g += text(hi,21,t("MML intervals","MML 完整区间"),"end");
    const edge = lo + .06*(hi-lo);
    g += `<path d="M${lo} 88 H${edge} L${hi} 120 H${lo} Z" fill="#eff4fa"/>`;
    g += line(lo,88,edge,88,"#333") + text(lo+6,111,t("Detail · 0 to 0.06","局部放大 · 0 至 0.06"),"start");
    for (const [end,y,divs] of [[1000,42,w<540?5:10],[60,159,w<510?3:6]]) {
      const x = j => lo + j/end*(hi-lo);
      intervals.slice(0,6).forEach((a,i) => {
        const l = x(a.lower*1000), r = x(Math.min(a.upper*1000,end));
        g += rect(l,y,r-l,24,hits[i] ? "#286aa1" : "url(#stripe)");
        if (end === 60) {
          if (i) g += line(l,y,l,y+24,"white",1.6);
          const mid = (l+r)/2;
          const label = i === 0 ? lo : i === 1 ? Math.max(mid,lo+25) : mid;
          g += text(label,y-18,a.id,"middle","bold") + line(label,y-14,mid,y-9,"#444");
        }
      });
      const gap = step * (hi-lo)/end;
      if (gap < 1) g += rect(x(samples[0]),y-8,hi-x(samples[0]),4,"#c84c19");
      else for (const j of samples) {
        if (j > end) break;
        g += line(x(j),y-8,x(j),y-1,"#c84c19",Math.min(2,gap*.56));
      }
      for (let j = 0; j <= divs; j++) {
        const value = j * end / divs;
        g += text(x(value),y+39,value/1000,j === 0 ? "start" : j === divs ? "end" : "middle");
      }
    }
    id("grid-plot").innerHTML = svg(w,205,t("Grid hits for P1 to P6", "P1 至 P6 的网格命中数")+" · "+hits.join(", "),g);
    id("grid-note").textContent = t(
      `P3 · 5 clusters · r ≈ [0.01076, 0.01486). The grid places ${hits[2]} ${hits[2] === 1 ? "point" : "points"} in this interval.`,
      `P3 · 5 群 · r ≈ [0.01076, 0.01486)。网格在该区间内取到 ${hits[2]} 个点。`);
  }

  function comparison() {
    for (const p of ["P6","P8","ref"]) drawMap(id("map-"+p.toLowerCase()),p,state.focus);
    const groups = state.focus === "all" ? [1,2,3,4,5,6,7,8,9] : [7,9];
    const refs = { all: labels, group: ["APS","MPS3","Sclerotome"], moved: ["MPS3"] }[state.focus];
    id("map-key").innerHTML = '<b>' + t("Clusters","群号") + '</b>' +
      groups.map(n => swatch(palette[n-1], n, n === 9 ? "diamond" : "")).join("") +
      '<b>' + t("Reference","参考注释") + '</b>' +
      refs.map(l => swatch(refColor(l),l,l === "MPS3" ? "diamond" : "")).join("");
    id("focus-note").textContent = {
      all:t("All 498 cells. Colors denote clusters in P6 and P8 and annotations in the reference panel.",
            "显示全部 498 个细胞。P6 与 P8 按群号着色，参考图按注释着色。"),
      group:t("P6 cluster 7 contains 59 APS, 22 MPS3 and 2 Sclerotome cells. All other cells are gray.",
              "P6 第 7 群由 59 个 APS、22 个 MPS3 和 2 个 Sclerotome 细胞组成。其他细胞以灰色显示。"),
      moved:t("The highlighted cells move from cluster 7 in P6 to cluster 9 in P8. All other memberships are unchanged.",
              "高亮细胞从 P6 第 7 群分到 P8 第 9 群，其他细胞归属保持不变。")
    }[state.focus];
  }

  function nine() {
    const p = partAt(+state.nine).id;
    drawMap(id("pivot-map"), p, "zoom");
    const k = group(p,pivot.index);
    const counts = [7,9].map(g => [...parts[p].labels].filter(c => +c === g).length);
    id("pivot-readout").innerHTML = "<strong>" + p + " · " + pivot.name + " → " + t("cluster "+k, "第 "+k+" 群") + "</strong><br>" +
      swatch(palette[6],t("Cluster 7", "第 7 群")+" · "+counts[0])+"　　 " +
      swatch(palette[8],t("Cluster 9", "第 9 群")+" · "+counts[1],"diamond");
  }

  function crossDomain() {
    if (!state.budget || !state.method) return;
    for (const [dataset, row] of Object.entries(coverage)) {
      const n = row[state.method+state.budget], total = row.total, missing = total - n;
      const label = n + " / " + total;
      id(dataset).innerHTML = '<div class="mosaic" aria-hidden="true">' +
        '<i class="hit"></i>'.repeat(n) + '<i class="missed"></i>'.repeat(missing) +
        '</div><div class="fraction"><b>' + label + '</b><span>' + (100*n/total).toFixed(1) +
        '% · ' + t(missing+' missed', '遗漏 '+missing+' 种') + '</span></div>';
    }
    const step = state.budget === "61" ? 0.1 : 0.01;
    id("sampling-note").textContent = state.method === "grid" ?
      t(`The uniform grid includes both endpoints and uses a step of ${step}.`, `均匀网格包含两个端点，步长为 ${step}。`) :
      t("Starting at integers 0 through 6, sample the midpoint of the widest interval with different endpoint clusterings.",
        "从 0 到 6 的七个整数点开始，每次在两端分群不同的最宽区间中取中点。");
  }

  // One local move in the five-cell example from MATHEMATICAL_PROOF.md.
  function gains() {
    const w = id("gain-plot").clientWidth, h = 268, r = +state.gain;
    const X = x => 47 + x/2.5*(w-65), Y = y => 32 + (.2-y)*510;
    const functions = [
      ["B",.175,.15,"#8655b4"], ["C",.175,.125,"#1767aa"],
      ["D",.1,.05,"#c84c19"], ["E",.05,.05,"#087969"], [t("Stay","留群"),0,0,"#555"]
    ];
    let g = text(1,15,t("Modularity gain","模块度增益"),"start") + text(w-5,15,"r = "+r,"end","bold");
    for (const v of [-.2,-.1,0,.1,.2])
      g += line(X(0),Y(v),X(2.5),Y(v),"#ddd") + text(X(0)-10,Y(v)+4,v,"end");
    for (let i = 0; i <= 5; i++) g += text(X(i/2),h-10,i/2);
    for (const [,a,b,c] of functions) g += line(X(0),Y(a),X(2.5),Y(a-b*2.5),c,2.2);
    const chosen = r===0 ? 0 : r<=1 ? 1 : r<2 ? 2 : 4;
    const [,a,b,c] = functions[chosen];
    g += line(X(r),Y(.2),X(r),Y(-.2),"black");
    g += `<circle cx="${X(r)}" cy="${Y(a-r*b)}" r="5.5" stroke="black" stroke-width="1.5" fill="${c}"/>`;
    const message = [
      t("B and C tie. A joins B.","B 与 C 并列，A 加入 B。"), t("A joins C.","A 加入 C。"),
      t("C and D tie. A joins C.","C 与 D 并列，A 加入 C。"), t("A joins D.","A 加入 D。"),
      t("D ties with staying. A stays.","加入 D 与留群并列，A 留在原群。"), t("A stays.","A 留在原群。")
    ][r*2];
    id("gain-plot").innerHTML = svg(w,h,"r = "+r+" · "+message,g) +
      '<div class="legend">' + functions.map(([s,,,col]) => swatch(col,s)).join("") + '</div>';
    id("gain-result").textContent = "r = " + r + "　·　" + message;
  }

  const searches = [
    ["unrestricted", t("Full range","全部分辨率"), "#604399"],
    ["le101", t("Full range, ≤101 clusters","全部分辨率，≤101 群"), "#1767aa"],
    ["r15","[0, 15]","#087969"], ["r1","[0, 1]","#c84c19"]
  ];
  function runtime() {
    const w = id("time-plot").clientWidth, h = 294, n = +id("sample-size").value;
    const X = x => 54 + Math.log(x/1000)/Math.log(40)*(w-85);
    const Y = y => 253 - (Math.log10(y)+1)*38;
    let g = text(4,16,t("Time (s)","用时（秒）"),"start") + text(w-4,16,t("Cells","细胞数"),"end");
    for (const y of [.1,1,10,100,1000,10000]) {
      g += line(X(1000),Y(y),X(40000),Y(y),"#ddd");
      g += text(46,Y(y)+4,y>=1000 ? integer(y) : y,"end");
    }
    for (const [x] of times.r1) g += text(X(x),h-15,(x/1000)+"k","middle",x===n ? "bold" : "");
    g += line(X(n),Y(.1),X(n),Y(50000),"#aaa");
    let rows = "";
    for (const [key,name,col] of searches) {
      const list = times[key];
      const poly = list.map(([x,y]) => X(x)+","+Y(y)).join(" ");
      g += `<polyline stroke="${col}" fill="none" stroke-width="2" points="${poly}"/>`;
      for (const [x,y,s] of list) {
        const value = y.toFixed(2) + " ± " + s.toFixed(2);
        g += line(X(x),Y(y-s),X(x),Y(y+s),col,1.5);
        for (const z of [y-s,y+s]) g += line(X(x)-4,Y(z),X(x)+4,Y(z),col,1.5);
        g += `<circle cx="${X(x)}" cy="${Y(y)}" fill="${col}" r="${x===n?5:3}"><title>${name} · ${integer(x)} · ${value} s</title></circle>`;
        if (x===n) rows += '<tr><td>' + swatch(col,name) + '</td><td>' + value + '</td></tr>';
      }
    }
    id("time-data").innerHTML = rows;
    id("time-plot").innerHTML = svg(w,h,t("Runtime in seconds by cell count for four search settings","四种搜索范围下的细胞数与用时（秒）"),g);
  }

  function code() {
    for (const key of ["python","r"]) {
      id(key).hidden = state.code !== key;
      id(key + "-more").hidden = state.code !== key;
    }
    id("copy-status").textContent = "";
  }
  async function copyText(source, status, message) {
    status.textContent = "";
    try {
      await navigator.clipboard.writeText(source.textContent);
      status.textContent = message;
    } catch {
      source.closest("details")?.setAttribute("open", "");
      const range = document.createRange();
      range.selectNodeContents(source);
      const selection = window.getSelection();
      selection.removeAllRanges();
      selection.addRange(range);
      status.textContent = t("Text selected. Use Copy or press Ctrl+C or ⌘C.","文本已选中，请选择“复制”或按 Ctrl+C 或 ⌘C。");
    }
  }
  id("copy").onclick = () => copyText(id(state.code).querySelector("code"),
    id("copy-status"), t("Code copied.","代码已复制。"));
  const bibtex = id("bibtex").querySelector("code");
  id("copy-bibtex").onclick = () => copyText(bibtex,
    id("bibtex-status"), t("BibTeX copied.","BibTeX 已复制。"));
  id("download-bibtex").href = "data:text/plain;charset=utf-8," + encodeURIComponent(bibtex.textContent + "\n");

  document.documentElement.classList.add("js");
  id("include-zero").checked = initial.get("zero") === "1";
  id("include-zero").onchange = () => {
    grid();
    save("zero", Number(id("include-zero").checked), 0);
  };
  if (times.r1.some(([n]) => String(n) === initial.get("size")))
    id("sample-size").value = initial.get("size");
  id("sample-size").onchange = () => {
    runtime();
    save("size",id("sample-size").value,40000);
  };
  choices("grid-steps","step","100",grid);
  choices("focus","focus","group",comparison);
  choices("nine-picks","nine","2800",nine);
  choices("methods","method","grid",crossDomain);
  choices("budgets","budget","601",crossDomain);
  choices("gain-picks","gain","1",gains);
  if (location.hash === "#r" && !initial.has("code")) {
    initial.set("code", "r");
    url.searchParams.set("code", "r");
    syncLinks();
  }
  choices("languages","code","python",code);
  runtime();
  path();
  let frame;
  window.addEventListener("resize", () => {
    cancelAnimationFrame(frame);
    frame = requestAnimationFrame(() => {
      path();
      grid();
      comparison();
      nine();
      gains();
      runtime();
    });
  });
})();
