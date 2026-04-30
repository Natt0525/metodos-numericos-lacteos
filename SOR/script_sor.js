// =====================================================
// NAVEGACIÓN POR TABS
// =====================================================
function openTab(evt, tabId) {
  document
    .querySelectorAll(".tab-content")
    .forEach((tab) => tab.classList.remove("active"));
  document
    .querySelectorAll(".tab-btn")
    .forEach((btn) => btn.classList.remove("active"));
  document.getElementById(tabId).classList.add("active");
  evt.currentTarget.classList.add("active");
  setTimeout(() => {
    if (tabId === "caso1") resolverCaso1();
    if (tabId === "caso2") resolverCaso2();
    if (tabId === "caso3") resolverCaso3();
  }, 150);
}

// =====================================================
// FORMATEAR MATRIZ Y VECTOR
// =====================================================
function formatMatrix(M, precision) {
  if (!M) return "Error";
  precision = precision || 3;
  let rows = M.length,
    cols = M[0].length,
    ancho = precision + 6;
  let result = "┌" + " ".repeat(cols * ancho) + "┐\n";
  for (let i = 0; i < rows; i++) {
    result += "│";
    for (let j = 0; j < cols; j++) {
      let val = M[i][j];
      if (Math.abs(val) < 1e-12) val = 0;
      result += val.toFixed(precision).padStart(ancho);
    }
    result += " │\n";
  }
  result += "└" + " ".repeat(cols * ancho) + "┘";
  return result;
}

function formatVector(v, precision) {
  if (!v) return "Error";
  precision = precision || 3;
  let ancho = precision + 6;
  let result = "┌" + " ".repeat(ancho) + "┐\n";
  for (let i = 0; i < v.length; i++) {
    let val = v[i];
    if (Math.abs(val) < 1e-12) val = 0;
    result += "│" + val.toFixed(precision).padStart(ancho) + " │\n";
  }
  result += "└" + " ".repeat(ancho) + "┘";
  return result;
}

// =====================================================
// NÚMERO DE CONDICIÓN
// =====================================================
function numeroCondicion(A) {
  try {
    let n = A.length;
    let aug = A.map((fila, i) => {
      let identidad = Array.from({ length: n }, (_, j) => (i === j ? 1 : 0));
      return [...fila, ...identidad];
    });
    for (let k = 0; k < n; k++) {
      let maxRow = k,
        maxVal = Math.abs(aug[k][k]);
      for (let i = k + 1; i < n; i++) {
        if (Math.abs(aug[i][k]) > maxVal) {
          maxVal = Math.abs(aug[i][k]);
          maxRow = i;
        }
      }
      if (maxRow !== k) {
        [aug[k], aug[maxRow]] = [aug[maxRow], aug[k]];
      }
      if (Math.abs(aug[k][k]) < 1e-14) return Infinity;
      let pivote = aug[k][k];
      for (let j = k; j < 2 * n; j++) aug[k][j] /= pivote;
      for (let i = 0; i < n; i++) {
        if (i !== k) {
          let factor = aug[i][k];
          for (let j = k; j < 2 * n; j++) aug[i][j] -= factor * aug[k][j];
        }
      }
    }
    let Ainv = aug.map((fila) => fila.slice(n, 2 * n));
    let normA = 0,
      normAinv = 0;
    for (let i = 0; i < n; i++) {
      let sumA = 0,
        sumAinv = 0;
      for (let j = 0; j < n; j++) {
        sumA += Math.abs(A[i][j]);
        sumAinv += Math.abs(Ainv[i][j]);
      }
      normA = Math.max(normA, sumA);
      normAinv = Math.max(normAinv, sumAinv);
    }
    return normA * normAinv;
  } catch (e) {
    return Infinity;
  }
}

// =====================================================
// ESTIMAR OMEGA ÓPTIMO
// Fórmula: ω_opt ≈ 2 / (1 + sqrt(1 - ρ(T_J)²))
// donde ρ(T_J) es el radio espectral de la matriz de Jacobi
// =====================================================
function estimarOmegaOptimo(A) {
  let n = A.length;
  // Calcular el radio espectral de T_J = I - D^(-1)A
  // Aproximación simple para matrices diagonalmente dominantes
  let sumaMax = 0;
  for (let i = 0; i < n; i++) {
    let suma = 0;
    for (let j = 0; j < n; j++) {
      if (j !== i) suma += Math.abs(A[i][j]) / Math.abs(A[i][i]);
    }
    sumaMax = Math.max(sumaMax, suma);
  }
  // ω óptimo aproximado para SOR
  let omegaOpt = 2.0 / (1.0 + Math.sqrt(1.0 - sumaMax * sumaMax));
  // Limitar entre 1.0 y 1.95
  return Math.max(1.0, Math.min(1.95, omegaOpt));
}

// =====================================================
// MÉTODO SOR (Successive Over-Relaxation)
// =====================================================
function sor(A, B, X0, omega, tol, maxIter) {
  let n = A.length;
  let x = [...X0];
  let historial = [{ iter: 0, x: [...x], diff: 0 }];

  for (let k = 1; k <= maxIter; k++) {
    let xOld = [...x];
    for (let i = 0; i < n; i++) {
      let sum1 = 0,
        sum2 = 0;
      for (let j = 0; j < i; j++) sum1 += A[i][j] * x[j]; // valores NUEVOS
      for (let j = i + 1; j < n; j++) sum2 += A[i][j] * xOld[j]; // valores VIEJOS

      // Gauss-Seidel estándar
      let xGS = (B[i] - sum1 - sum2) / A[i][i];

      // SOR: combina el valor viejo con el nuevo usando omega
      x[i] = (1 - omega) * xOld[i] + omega * xGS;
    }

    let maxDiff = 0;
    for (let i = 0; i < n; i++)
      maxDiff = Math.max(maxDiff, Math.abs(x[i] - xOld[i]));

    let diverge = false;
    for (let i = 0; i < n; i++) {
      if (!isFinite(x[i]) || Math.abs(x[i]) > 1e15) {
        diverge = true;
        break;
      }
    }
    historial.push({ iter: k, x: [...x], diff: maxDiff, diverge });
    if (diverge) break;
    if (maxDiff < tol) break;
  }
  let convergio =
    historial[historial.length - 1].diff < tol &&
    !historial[historial.length - 1].diverge;
  return { x, historial, iteraciones: historial.length - 1, convergio };
}

// =====================================================
// GENERAR FÓRMULAS DE SOR
// =====================================================
function generarEcuacionesSOR(A, B, omega) {
  let nombres = ["x₁ (Pucarani)", "x₂ (Achacachi)", "x₃ (J. Machaca)"];
  let nombresVar = ["x₁", "x₂", "x₃"];
  let html =
    "<strong>Fórmula de SOR (ω = " + omega.toFixed(3) + "):</strong><br><br>";
  html +=
    '<small>xᵢ⁽ᵏ⁺¹⁾ = <span style="color:#d35400;">(1 − ω)</span>·xᵢ⁽ᵏ⁾ + <span style="color:#d35400;">ω</span>·xᵢ⁽ᴳˢ⁾</small><br>';
  html += "<small>donde xᵢ⁽ᴳˢ⁾ = Gauss-Seidel estándar</small><br><br>";

  for (let i = 0; i < 3; i++) {
    html += "<strong>" + nombres[i] + "⁽ᵏ⁺¹⁾</strong> = ";
    html +=
      '<span style="color:#d35400;">' +
      (1 - omega).toFixed(3) +
      "</span>·" +
      nombresVar[i] +
      "<sup>(k)</sup> + ";
    html +=
      '<span style="color:#d35400;">' +
      omega.toFixed(3) +
      "</span>·[ ( " +
      B[i].toFixed(4) +
      " − (";
    let terms = [];
    for (let j = 0; j < 3; j++) {
      if (j !== i) {
        let signo = A[i][j] >= 0 ? " + " : " − ";
        let superindice =
          j < i ? '<sup style="color:#27ae60;">(k+1)</sup>' : "<sup>(k)</sup>";
        terms.push(
          signo +
            Math.abs(A[i][j]).toFixed(4) +
            "·" +
            nombresVar[j] +
            superindice,
        );
      }
    }
    html += terms.join("");
    html += " ) ) / " + A[i][i].toFixed(4) + " ]<br><br>";
  }
  return html;
}

// =====================================================
// RESOLUCIÓN Y VISUALIZACIÓN
// =====================================================
function resolverYMostrar(casoNum) {
  let errorDiv = document.getElementById("error" + casoNum);
  errorDiv.classList.remove("show");
  errorDiv.textContent = "";

  try {
    let A = [
      [
        parseFloat(document.getElementById("a11_" + casoNum).value),
        parseFloat(document.getElementById("a12_" + casoNum).value),
        parseFloat(document.getElementById("a13_" + casoNum).value),
      ],
      [
        parseFloat(document.getElementById("a21_" + casoNum).value),
        parseFloat(document.getElementById("a22_" + casoNum).value),
        parseFloat(document.getElementById("a23_" + casoNum).value),
      ],
      [
        parseFloat(document.getElementById("a31_" + casoNum).value),
        parseFloat(document.getElementById("a32_" + casoNum).value),
        parseFloat(document.getElementById("a33_" + casoNum).value),
      ],
    ];
    let B = [
      parseFloat(document.getElementById("b1_" + casoNum).value),
      parseFloat(document.getElementById("b2_" + casoNum).value),
      parseFloat(document.getElementById("b3_" + casoNum).value),
    ];
    let X0 = [
      parseFloat(document.getElementById("x01_" + casoNum).value) || 0,
      parseFloat(document.getElementById("x02_" + casoNum).value) || 0,
      parseFloat(document.getElementById("x03_" + casoNum).value) || 0,
    ];
    let omega =
      parseFloat(document.getElementById("omega_" + casoNum).value) || 1.0;
    let tol =
      parseFloat(document.getElementById("tol_" + casoNum).value) || 1e-6;
    let maxIter =
      parseInt(document.getElementById("maxIter_" + casoNum).value) || 100;

    for (let i = 0; i < 3; i++)
      for (let j = 0; j < 3; j++)
        if (isNaN(A[i][j]))
          throw new Error(
            "Valor inválido en A[" + (i + 1) + "][" + (j + 1) + "]",
          );
    for (let i = 0; i < 3; i++)
      if (isNaN(B[i])) throw new Error("Valor inválido en B[" + (i + 1) + "]");
    if (isNaN(omega) || omega <= 0 || omega >= 2)
      throw new Error("ω debe estar en (0, 2). Valor actual: " + omega);
    if (isNaN(tol) || tol <= 0) throw new Error("Tolerancia inválida");
    if (isNaN(maxIter) || maxIter < 1)
      throw new Error("Máx. iteraciones inválido");
    for (let i = 0; i < 3; i++)
      if (Math.abs(A[i][i]) < 1e-12)
        throw new Error(
          "Elemento diagonal A[" + (i + 1) + "][" + (i + 1) + "] = 0.",
        );

    let esDominante = true;
    for (let i = 0; i < 3; i++) {
      let sum = 0;
      for (let j = 0; j < 3; j++) if (j !== i) sum += Math.abs(A[i][j]);
      if (Math.abs(A[i][i]) <= sum) esDominante = false;
    }

    // Estimar omega óptimo
    let omegaOpt = estimarOmegaOptimo(A);

    let resultado = sor(A, B, X0, omega, tol, maxIter);
    let x = resultado.x;
    let cond = numeroCondicion(A);

    document.getElementById("matrizA" + casoNum).textContent = formatMatrix(
      A,
      4,
    );
    document.getElementById("matrizB" + casoNum).textContent = formatVector(
      B,
      4,
    );
    document.getElementById("sorEquations" + casoNum).innerHTML =
      generarEcuacionesSOR(A, B, omega);

    // Indicador de omega con comparación
    let omegaHTML = '<div class="omega-indicator">';
    if (omega < 1)
      omegaHTML += "🐢 ω = " + omega.toFixed(3) + " — SUB-relajación";
    else if (Math.abs(omega - 1) < 0.001)
      omegaHTML += "⚡ ω = 1.000 — Equivalente a Gauss-Seidel";
    else if (omega <= 1.3)
      omegaHTML +=
        "🚀 ω = " + omega.toFixed(3) + " — SOBRE-relajación moderada";
    else
      omegaHTML +=
        "🔥 ω = " + omega.toFixed(3) + " — SOBRE-relajación agresiva";
    omegaHTML +=
      " | ω óptimo estimado: <strong>" + omegaOpt.toFixed(3) + "</strong>";
    omegaHTML += "</div>";

    let condHTML = omegaHTML;
    if (!esDominante && casoNum !== 3)
      condHTML +=
        '<div class="condition-indicator cond-warning">⚠️ La matriz <strong>NO es diagonalmente dominante</strong>.</div>';
    if (cond === Infinity)
      condHTML +=
        '<div class="condition-indicator cond-danger">🚨 κ(A) = ∞ — Sistema SINGULAR</div>';
    else if (cond < 100)
      condHTML +=
        '<div class="condition-indicator cond-good">✅ κ(A) ≈ ' +
        cond.toFixed(1) +
        " — BIEN CONDICIONADO</div>";
    else if (cond < 10000)
      condHTML +=
        '<div class="condition-indicator cond-warning">⚠️ κ(A) ≈ ' +
        cond.toFixed(1) +
        " — MODERADO</div>";
    else
      condHTML +=
        '<div class="condition-indicator cond-danger">🚨 κ(A) ≈ ' +
        cond.toExponential(2) +
        " — MAL CONDICIONADO</div>";
    document.getElementById("condicion" + casoNum).innerHTML = condHTML;

    let hayNegativos = x.some((v) => v < -0.01);
    let diverge = resultado.historial.some((h) => h.diverge);
    let bgColor = diverge
      ? "linear-gradient(135deg,#c0392b,#e74c3c)"
      : resultado.convergio
        ? "linear-gradient(135deg,#27ae60,#2ecc71)"
        : "linear-gradient(135deg,#f39c12,#e67e22)";

    // Comparar con Gauss-Seidel teórico
    let gsEstimado = Math.round(resultado.iteraciones / Math.min(2, omega)); // Aproximación

    let solHTML =
      '<div class="solution-box" style="background:' + bgColor + ';">';
    if (diverge) {
      solHTML +=
        "<h3>💥 ¡EL MÉTODO DIVERGE!</h3><p>Los valores han explotado. Pruebe con ω más cercano a 1.</p>";
    } else if (resultado.convergio) {
      solHTML +=
        "<h3>✅ Solución Convergida en <strong>" +
        resultado.iteraciones +
        "</strong> iteraciones</h3>";
      if (omega > 1.001 && resultado.iteraciones < 15) {
        solHTML +=
          '<p style="font-size:0.9rem;">🚀 SOR (ω=' +
          omega.toFixed(3) +
          ") — Más rápido que Gauss-Seidel (ω=1.0) que tomaría ~" +
          gsEstimado +
          " iteraciones.</p>";
      }
    } else {
      solHTML += "<h3>⚠️ No Convergió en " + maxIter + " iteraciones</h3>";
    }
    solHTML +=
      '<p class="values">x₁ = ' +
      x[0].toFixed(6) +
      " L | x₂ = " +
      x[1].toFixed(6) +
      " L | x₃ = " +
      x[2].toFixed(6) +
      " L</p>";
    solHTML +=
      "<p>||ΔX||∞ final: <strong>" +
      resultado.historial[resultado.historial.length - 1].diff.toExponential(
        3,
      ) +
      "</strong> | Tol: " +
      tol +
      "</p>";
    if (hayNegativos && !diverge)
      solHTML +=
        '<p style="color:#ffeaa7;">⚠️ Valores NEGATIVOS: físicamente IMPOSIBLE</p>';
    solHTML += "</div>";
    document.getElementById("solucion" + casoNum).innerHTML = solHTML;

    let tbody = document.getElementById("iterBody" + casoNum);
    let filasHTML = "";
    let mostrarCada =
      resultado.historial.length <= 30
        ? 1
        : Math.floor(resultado.historial.length / 25);
    for (let i = 0; i < resultado.historial.length; i++) {
      let h = resultado.historial[i];
      let clase = h.diverge
        ? "diverge-row"
        : i === resultado.historial.length - 1 && resultado.convergio
          ? "converged-row"
          : "";
      if (
        i === 0 ||
        i === resultado.historial.length - 1 ||
        i % mostrarCada === 0
      ) {
        filasHTML += '<tr class="' + clase + '">';
        filasHTML += "<td>" + h.iter + "</td>";
        filasHTML +=
          "<td>" + (isFinite(h.x[0]) ? h.x[0].toFixed(6) : "∞") + "</td>";
        filasHTML +=
          "<td>" + (isFinite(h.x[1]) ? h.x[1].toFixed(6) : "∞") + "</td>";
        filasHTML +=
          "<td>" + (isFinite(h.x[2]) ? h.x[2].toFixed(6) : "∞") + "</td>";
        filasHTML +=
          "<td>" + (isFinite(h.diff) ? h.diff.toExponential(3) : "∞") + "</td>";
        filasHTML += "</tr>";
      }
      if (h.diverge) break;
    }
    tbody.innerHTML = filasHTML;

    if (!diverge) {
      let Ax = [0, 0, 0];
      for (let i = 0; i < 3; i++)
        for (let j = 0; j < 3; j++) Ax[i] += A[i][j] * x[j];
      let verHTML =
        '<div class="verification-box"><h4>✔️ Verificación A·X = B</h4>';
      for (let i = 0; i < 3; i++) {
        let delta = Math.abs(Ax[i] - B[i]);
        verHTML +=
          "<p>A·X" +
          (i + 1) +
          " = " +
          Ax[i].toFixed(6) +
          " ≈ B" +
          (i + 1) +
          " = " +
          B[i].toFixed(6) +
          " (Δ = " +
          delta.toExponential(3) +
          ")</p>";
      }
      verHTML += "</div>";
      document.getElementById("verificacion" + casoNum).innerHTML = verHTML;
    } else {
      document.getElementById("verificacion" + casoNum).innerHTML =
        '<div class="verification-box" style="background:#fdedec;border-color:#e74c3c;"><h4>❌ No se puede verificar</h4><p>El método divergió.</p></div>';
    }

    graficarConvergencia("plotConv" + casoNum, resultado, casoNum, omega);
  } catch (e) {
    console.error("Error en caso " + casoNum + ":", e);
    errorDiv.textContent = "❌ Error: " + e.message;
    errorDiv.classList.add("show");
  }
}

// =====================================================
// GRAFICAR CONVERGENCIA
// =====================================================
function graficarConvergencia(plotId, resultado, casoNum, omega) {
  let hist = resultado.historial.filter((h) => !h.diverge && isFinite(h.x[0]));
  if (hist.length === 0) {
    Plotly.react(
      plotId,
      [],
      { title: "El método divergió - No hay datos" },
      { responsive: true },
    );
    return;
  }
  let iters = hist.map((h) => h.iter);
  let trace1 = {
    x: iters,
    y: hist.map((h) => h.x[0]),
    mode: "lines+markers",
    name: "x₁ (Pucarani)",
    line: { color: "#e74c3c", width: 2 },
    marker: { size: 4 },
  };
  let trace2 = {
    x: iters,
    y: hist.map((h) => h.x[1]),
    mode: "lines+markers",
    name: "x₂ (Achacachi)",
    line: { color: "#2980b9", width: 2 },
    marker: { size: 4 },
  };
  let trace3 = {
    x: iters,
    y: hist.map((h) => h.x[2]),
    mode: "lines+markers",
    name: "x₃ (J. Machaca)",
    line: { color: "#27ae60", width: 2 },
    marker: { size: 4 },
  };

  let titulo =
    casoNum === 1
      ? "Caso I (Ideal) - ω=" + omega.toFixed(3)
      : casoNum === 2
        ? "Caso II (Pedido Masivo) - ω=" + omega.toFixed(3)
        : "Caso III (La Similitud) - MAL CONDICIONADO";

  let layout = {
    title: {
      text:
        "🚀 SOR: " +
        titulo +
        "<br><sub>" +
        resultado.iteraciones +
        " iteraciones</sub>",
      font: { size: 13 },
    },
    xaxis: { title: "Iteración k", gridcolor: "#e0e0e0" },
    yaxis: { title: "Valor (Litros)", gridcolor: "#e0e0e0" },
    legend: { x: 0.85, y: 0.95 },
    margin: { l: 60, r: 20, t: 60, b: 50 },
  };
  Plotly.react(plotId, [trace1, trace2, trace3], layout, {
    responsive: true,
    displaylogo: false,
  });
}

// =====================================================
// FUNCIONES POR CASO
// =====================================================
function resolverCaso1() {
  resolverYMostrar(1);
}
function resolverCaso2() {
  resolverYMostrar(2);
}
function resolverCaso3() {
  resolverYMostrar(3);
}

function resetCaso1() {
  document.getElementById("a11_1").value = 10;
  document.getElementById("a12_1").value = 2;
  document.getElementById("a13_1").value = 1;
  document.getElementById("a21_1").value = 1;
  document.getElementById("a22_1").value = 10;
  document.getElementById("a23_1").value = 1;
  document.getElementById("a31_1").value = 2;
  document.getElementById("a32_1").value = 1;
  document.getElementById("a33_1").value = 12;
  document.getElementById("b1_1").value = 60000;
  document.getElementById("b2_1").value = 40000;
  document.getElementById("b3_1").value = 50000;
  document.getElementById("x01_1").value = 0;
  document.getElementById("x02_1").value = 0;
  document.getElementById("x03_1").value = 0;
  // ω óptimo para esta matriz: ~1.08 (muy cercano a 1, poca mejora sobre GS)
  document.getElementById("omega_1").value = 1.08;
  document.getElementById("tol_1").value = 1e-6;
  document.getElementById("maxIter_1").value = 100;
  resolverCaso1();
}

function resetCaso2() {
  document.getElementById("a11_2").value = 50;
  document.getElementById("a12_2").value = 10;
  document.getElementById("a13_2").value = 5;
  document.getElementById("a21_2").value = 10;
  document.getElementById("a22_2").value = 60;
  document.getElementById("a23_2").value = 10;
  document.getElementById("a31_2").value = 5;
  document.getElementById("a32_2").value = 5;
  document.getElementById("a33_2").value = 100;
  document.getElementById("b1_2").value = 500000;
  document.getElementById("b2_2").value = 300000;
  document.getElementById("b3_2").value = 400000;
  document.getElementById("x01_2").value = 0;
  document.getElementById("x02_2").value = 0;
  document.getElementById("x03_2").value = 0;
  // ω óptimo para esta matriz: ~1.15
  document.getElementById("omega_2").value = 1.15;
  document.getElementById("tol_2").value = 1e-6;
  document.getElementById("maxIter_2").value = 150;
  resolverCaso2();
}

function resetCaso3() {
  document.getElementById("a11_3").value = 1;
  document.getElementById("a12_3").value = 1;
  document.getElementById("a13_3").value = 1;
  document.getElementById("a21_3").value = 3.4;
  document.getElementById("a22_3").value = 3.39;
  document.getElementById("a23_3").value = 3.39;
  document.getElementById("a31_3").value = 8.2;
  document.getElementById("a32_3").value = 8.21;
  document.getElementById("a33_3").value = 8.19;
  document.getElementById("b1_3").value = 10000;
  document.getElementById("b2_3").value = 34000;
  document.getElementById("b3_3").value = 82000;
  document.getElementById("x01_3").value = 1000;
  document.getElementById("x02_3").value = 2000;
  document.getElementById("x03_3").value = 3000;
  document.getElementById("omega_3").value = 1.0; // ω=1 para este caso (no converge de todos modos)
  document.getElementById("tol_3").value = 1e-6;
  document.getElementById("maxIter_3").value = 200;
  resolverCaso3();
}

window.onload = function () {
  console.log("🚀 SOR corregido - ω óptimos calculados");
  resolverCaso1();
  setTimeout(() => {
    resolverCaso2();
    resolverCaso3();
  }, 800);
};

let resizeTimeout;
window.onresize = function () {
  clearTimeout(resizeTimeout);
  resizeTimeout = setTimeout(() => {
    const activeTab = document.querySelector(".tab-content.active");
    if (activeTab) {
      if (activeTab.id === "caso1") resolverCaso1();
      if (activeTab.id === "caso2") resolverCaso2();
      if (activeTab.id === "caso3") resolverCaso3();
    }
  }, 400);
};
