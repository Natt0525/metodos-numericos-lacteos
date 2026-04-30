// =====================================================
// NAVEGACIÓN POR TABS
// =====================================================
function openTab(evt, tabId) {
    document.querySelectorAll('.tab-content').forEach(tab => tab.classList.remove('active'));
    document.querySelectorAll('.tab-btn').forEach(btn => btn.classList.remove('active'));
    document.getElementById(tabId).classList.add('active');
    evt.currentTarget.classList.add('active');
    setTimeout(() => {
        if (tabId === 'caso1') resolverCaso1();
        if (tabId === 'caso2') resolverCaso2();
        if (tabId === 'caso3') resolverCaso3();
    }, 150);
}

// =====================================================
// FORMATEAR MATRIZ Y VECTOR
// =====================================================
function formatMatrix(M, precision) {
    if (!M) return 'Error';
    precision = precision || 3;
    let rows = M.length, cols = M[0].length, ancho = precision + 6;
    let result = '┌' + ' '.repeat(cols * ancho) + '┐\n';
    for (let i = 0; i < rows; i++) {
        result += '│';
        for (let j = 0; j < cols; j++) {
            let val = M[i][j];
            if (Math.abs(val) < 1e-12) val = 0;
            result += val.toFixed(precision).padStart(ancho);
        }
        result += ' │\n';
    }
    result += '└' + ' '.repeat(cols * ancho) + '┘';
    return result;
}

function formatVector(v, precision) {
    if (!v) return 'Error';
    precision = precision || 3;
    let ancho = precision + 6;
    let result = '┌' + ' '.repeat(ancho) + '┐\n';
    for (let i = 0; i < v.length; i++) {
        let val = v[i];
        if (Math.abs(val) < 1e-12) val = 0;
        result += '│' + val.toFixed(precision).padStart(ancho) + ' │\n';
    }
    result += '└' + ' '.repeat(ancho) + '┘';
    return result;
}

// =====================================================
// NÚMERO DE CONDICIÓN (aproximado)
// =====================================================
function numeroCondicion(A) {
    try {
        let n = A.length;
        let aug = A.map((fila, i) => {
            let identidad = Array.from({length: n}, (_, j) => (i === j ? 1 : 0));
            return [...fila, ...identidad];
        });
        for (let k = 0; k < n; k++) {
            let maxRow = k, maxVal = Math.abs(aug[k][k]);
            for (let i = k + 1; i < n; i++) {
                if (Math.abs(aug[i][k]) > maxVal) { maxVal = Math.abs(aug[i][k]); maxRow = i; }
            }
            if (maxRow !== k) { [aug[k], aug[maxRow]] = [aug[maxRow], aug[k]]; }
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
        let Ainv = aug.map(fila => fila.slice(n, 2 * n));
        let normA = 0, normAinv = 0;
        for (let i = 0; i < n; i++) {
            let sumA = 0, sumAinv = 0;
            for (let j = 0; j < n; j++) { sumA += Math.abs(A[i][j]); sumAinv += Math.abs(Ainv[i][j]); }
            normA = Math.max(normA, sumA);
            normAinv = Math.max(normAinv, sumAinv);
        }
        return normA * normAinv;
    } catch (e) { return Infinity; }
}

// =====================================================
// GRADIENTE CONJUGADO PRECONDICIONADO
// Algoritmo Mz (Suñagua, 2020 - Algoritmo 2)
// Precondicionador de Jacobi: M = diag(A)
// =====================================================
function gradienteConjugadoPrecond(A, B, X0, tol, maxIter) {
    let n = A.length;
    let x = [...X0];
    
    // Calcular residuo inicial r0 = b - Ax0
    let r = new Array(n).fill(0);
    for (let i = 0; i < n; i++) {
        r[i] = B[i];
        for (let j = 0; j < n; j++) r[i] -= A[i][j] * x[j];
    }
    
    // Precondicionador de Jacobi: M = diag(A)
    // Resolver Mz = r  =>  z_i = r_i / A[i][i]
    let M_inv = A.map((row, i) => 1.0 / row[i]);
    let z = r.map((val, i) => M_inv[i] * val);
    
    // p1 = z0
    let p = [...z];
    let rz_old = 0;
    for (let i = 0; i < n; i++) rz_old += r[i] * z[i];
    
    let historial = [{ iter: 0, x: [...x], rNorm: Math.sqrt(r.reduce((s,v) => s + v*v, 0)), alpha: 0, beta: 0 }];
    
    for (let k = 1; k <= maxIter; k++) {
        // Calcular Ap
        let Ap = new Array(n).fill(0);
        for (let i = 0; i < n; i++)
            for (let j = 0; j < n; j++)
                Ap[i] += A[i][j] * p[j];
        
        // alpha_k = r_{k-1}^T z_{k-1} / p_k^T A p_k
        let pAp = 0;
        for (let i = 0; i < n; i++) pAp += p[i] * Ap[i];
        let alpha = rz_old / pAp;
        
        // x_k = x_{k-1} + alpha_k * p_k
        for (let i = 0; i < n; i++) x[i] += alpha * p[i];
        
        // r_k = r_{k-1} - alpha_k * A * p_k
        for (let i = 0; i < n; i++) r[i] -= alpha * Ap[i];
        
        let rNorm = Math.sqrt(r.reduce((s,v) => s + v*v, 0));
        
        // Resolver Mz_k = r_k
        for (let i = 0; i < n; i++) z[i] = M_inv[i] * r[i];
        
        let rz_new = 0;
        for (let i = 0; i < n; i++) rz_new += r[i] * z[i];
        
        historial.push({ iter: k, x: [...x], rNorm: rNorm, alpha: alpha, beta: k > 1 ? rz_new / rz_old : 0 });
        
        if (rNorm < tol) break;
        
        // beta_k = r_k^T z_k / r_{k-1}^T z_{k-1}
        let beta = rz_new / rz_old;
        
        // p_{k+1} = z_k + beta_k * p_k
        for (let i = 0; i < n; i++) p[i] = z[i] + beta * p[i];
        
        rz_old = rz_new;
    }
    
    let convergio = historial[historial.length - 1].rNorm < tol;
    return { x, historial, iteraciones: historial.length - 1, convergio };
}

// =====================================================
// RESOLUCIÓN Y VISUALIZACIÓN
// =====================================================
function resolverYMostrar(casoNum) {
    let errorDiv = document.getElementById('error' + casoNum);
    errorDiv.classList.remove('show');
    errorDiv.textContent = '';

    try {
        let A = [
            [parseFloat(document.getElementById('a11_' + casoNum).value), parseFloat(document.getElementById('a12_' + casoNum).value), parseFloat(document.getElementById('a13_' + casoNum).value)],
            [parseFloat(document.getElementById('a21_' + casoNum).value), parseFloat(document.getElementById('a22_' + casoNum).value), parseFloat(document.getElementById('a23_' + casoNum).value)],
            [parseFloat(document.getElementById('a31_' + casoNum).value), parseFloat(document.getElementById('a32_' + casoNum).value), parseFloat(document.getElementById('a33_' + casoNum).value)]
        ];
        let B = [
            parseFloat(document.getElementById('b1_' + casoNum).value),
            parseFloat(document.getElementById('b2_' + casoNum).value),
            parseFloat(document.getElementById('b3_' + casoNum).value)
        ];
        let X0 = [
            parseFloat(document.getElementById('x01_' + casoNum).value) || 0,
            parseFloat(document.getElementById('x02_' + casoNum).value) || 0,
            parseFloat(document.getElementById('x03_' + casoNum).value) || 0
        ];
        let tol = parseFloat(document.getElementById('tol_' + casoNum).value) || 1e-10;
        let maxIter = parseInt(document.getElementById('maxIter_' + casoNum).value) || 50;

        // Validar simetría
        let esSimetrica = true;
        for (let i = 0; i < 3; i++)
            for (let j = i+1; j < 3; j++)
                if (Math.abs(A[i][j] - A[j][i]) > 1e-6) esSimetrica = false;

        // Validar diagonal positiva (necesaria para SPD)
        let diagPositiva = A.every((row, i) => row[i] > 0);

        for (let i = 0; i < 3; i++)
            for (let j = 0; j < 3; j++)
                if (isNaN(A[i][j])) throw new Error('Valor inválido en A[' + (i+1) + '][' + (j+1) + ']');
        for (let i = 0; i < 3; i++)
            if (isNaN(B[i])) throw new Error('Valor inválido en B[' + (i+1) + ']');

        let resultado = gradienteConjugadoPrecond(A, B, X0, tol, maxIter);
        let x = resultado.x;
        let cond = numeroCondicion(A);

        document.getElementById('matrizA' + casoNum).textContent = formatMatrix(A, 4);
        document.getElementById('matrizB' + casoNum).textContent = formatVector(B, 4);

        // Mostrar precondicionador
        let precondHTML = '<div class="preconditioner-box">';
        precondHTML += '<h4>🔧 Precondicionador de Jacobi</h4>';
        precondHTML += '<p>M = diag(A) = diag(' + A[0][0].toFixed(2) + ', ' + A[1][1].toFixed(2) + ', ' + A[2][2].toFixed(2) + ')</p>';
        precondHTML += '<small>Según Suñagua (2020): "Un precondicionador trivial que puede ser útil es C = diag(A)<sup>-1</sup>"</small>';
        precondHTML += '</div>';

        let condHTML = precondHTML;
        if (!esSimetrica) condHTML += '<div class="condition-indicator cond-warning">⚠️ La matriz <strong>NO es simétrica</strong>. El GC está diseñado para sistemas SPD.</div>';
        if (!diagPositiva) condHTML += '<div class="condition-indicator cond-warning">⚠️ La diagonal <strong>no es toda positiva</strong>. Puede no ser definida positiva.</div>';
        if (cond === Infinity) condHTML += '<div class="condition-indicator cond-danger">🚨 κ(A) = ∞</div>';
        else if (cond < 100) condHTML += '<div class="condition-indicator cond-good">✅ κ(A) ≈ ' + cond.toFixed(1) + ' — BIEN CONDICIONADO</div>';
        else if (cond < 10000) condHTML += '<div class="condition-indicator cond-warning">⚠️ κ(A) ≈ ' + cond.toFixed(1) + ' — MODERADO</div>';
        else condHTML += '<div class="condition-indicator cond-danger">🚨 κ(A) ≈ ' + cond.toExponential(2) + ' — MAL CONDICIONADO (el precondicionador ayuda)</div>';
        document.getElementById('condicion' + casoNum).innerHTML = condHTML;

        let bgColor = resultado.convergio ? 'linear-gradient(135deg,#27ae60,#2ecc71)' : 'linear-gradient(135deg,#f39c12,#e67e22)';
        let solHTML = '<div class="solution-box" style="background:' + bgColor + ';">';
        if (resultado.convergio) {
            solHTML += '<h3>✅ Solución en <strong>' + resultado.iteraciones + '</strong> iteraciones</h3>';
            solHTML += '<p style="font-size:0.9rem;">🎯 Gradiente Conjugado: teóricamente exacto en n=' + 3 + ' iteraciones. Con precondicionador, ||rₖ||₂ desciende más rápido.</p>';
        } else {
            solHTML += '<h3>⚠️ No convergió en ' + maxIter + ' iteraciones</h3>';
        }
        solHTML += '<p class="values">x₁ = ' + x[0].toFixed(6) + ' L | x₂ = ' + x[1].toFixed(6) + ' L | x₃ = ' + x[2].toFixed(6) + ' L</p>';
        solHTML += '<p>||r||₂ final: <strong>' + resultado.historial[resultado.historial.length-1].rNorm.toExponential(3) + '</strong></p>';
        solHTML += '</div>';
        document.getElementById('solucion' + casoNum).innerHTML = solHTML;

        let tbody = document.getElementById('iterBody' + casoNum);
        let filasHTML = '';
        for (let i = 0; i < resultado.historial.length; i++) {
            let h = resultado.historial[i];
            let clase = (i === resultado.historial.length - 1 && resultado.convergio) ? 'converged-row' : '';
            filasHTML += '<tr class="' + clase + '">';
            filasHTML += '<td>' + h.iter + '</td>';
            filasHTML += '<td>' + h.x[0].toFixed(6) + '</td>';
            filasHTML += '<td>' + h.x[1].toFixed(6) + '</td>';
            filasHTML += '<td>' + h.x[2].toFixed(6) + '</td>';
            filasHTML += '<td>' + h.rNorm.toExponential(3) + '</td>';
            filasHTML += '<td>' + (h.alpha !== 0 ? h.alpha.toFixed(6) : '—') + '</td>';
            filasHTML += '<td>' + (h.beta !== 0 ? h.beta.toFixed(6) : '—') + '</td>';
            filasHTML += '</tr>';
        }
        tbody.innerHTML = filasHTML;

        let Ax = [0,0,0];
        for (let i = 0; i < 3; i++)
            for (let j = 0; j < 3; j++)
                Ax[i] += A[i][j] * x[j];
        let verHTML = '<div class="verification-box"><h4>✔️ Verificación A·X = B</h4>';
        for (let i = 0; i < 3; i++) {
            let delta = Math.abs(Ax[i] - B[i]);
            verHTML += '<p>A·X' + (i+1) + ' = ' + Ax[i].toFixed(6) + ' ≈ B' + (i+1) + ' = ' + B[i].toFixed(6) + ' (Δ = ' + delta.toExponential(3) + ')</p>';
        }
        verHTML += '</div>';
        document.getElementById('verificacion' + casoNum).innerHTML = verHTML;

        graficarConvergencia('plotConv' + casoNum, resultado, casoNum);

    } catch (e) {
        console.error('Error:', e);
        errorDiv.textContent = '❌ Error: ' + e.message;
        errorDiv.classList.add('show');
    }
}

function graficarConvergencia(plotId, resultado, casoNum) {
    let hist = resultado.historial;
    let iters = hist.map(h => h.iter);
    let rNorms = hist.map(h => h.rNorm);

    let trace = { x: iters, y: rNorms, mode: 'lines+markers', name: '||rₖ||₂',
        line: { color: '#16a085', width: 3 }, marker: { size: 6, color: '#0e6655' } };

    let layout = {
        title: { text: '🎯 Gradiente Conjugado Precondicionado - Norma del Residuo<br><sub>Caso ' + (casoNum===1?'I':casoNum===2?'II':'III') + ' | ' + resultado.iteraciones + ' iteraciones</sub>', font: { size: 13 } },
        xaxis: { title: 'Iteración k', gridcolor: '#e0e0e0', dtick: 1 },
        yaxis: { title: '||rₖ||₂ (Norma del residuo)', type: 'log', gridcolor: '#e0e0e0' },
        margin: { l: 60, r: 20, t: 60, b: 50 }
    };
    Plotly.react(plotId, [trace], layout, { responsive: true, displaylogo: false });
}

function resolverCaso1() { resolverYMostrar(1); }
function resolverCaso2() { resolverYMostrar(2); }
function resolverCaso3() { resolverYMostrar(3); }

function resetCaso1() {
    document.getElementById('a11_1').value = 10; document.getElementById('a12_1').value = 2; document.getElementById('a13_1').value = 1;
    document.getElementById('a21_1').value = 2; document.getElementById('a22_1').value = 8; document.getElementById('a23_1').value = 3;
    document.getElementById('a31_1').value = 1; document.getElementById('a32_1').value = 3; document.getElementById('a33_1').value = 6;
    document.getElementById('b1_1').value = 60000; document.getElementById('b2_1').value = 40000; document.getElementById('b3_1').value = 50000;
    document.getElementById('x01_1').value = 0; document.getElementById('x02_1').value = 0; document.getElementById('x03_1').value = 0;
    document.getElementById('tol_1').value = 1e-10; document.getElementById('maxIter_1').value = 50;
    resolverCaso1();
}

function resetCaso2() {
    document.getElementById('a11_2').value = 50; document.getElementById('a12_2').value = 10; document.getElementById('a13_2').value = 5;
    document.getElementById('a21_2').value = 10; document.getElementById('a22_2').value = 40; document.getElementById('a23_2').value = 8;
    document.getElementById('a31_2').value = 5; document.getElementById('a32_2').value = 8; document.getElementById('a33_2').value = 30;
    document.getElementById('b1_2').value = 500000; document.getElementById('b2_2').value = 300000; document.getElementById('b3_2').value = 200000;
    document.getElementById('x01_2').value = 0; document.getElementById('x02_2').value = 0; document.getElementById('x03_2').value = 0;
    document.getElementById('tol_2').value = 1e-10; document.getElementById('maxIter_2').value = 50;
    resolverCaso2();
}

function resetCaso3() {
    document.getElementById('a11_3').value = 100; document.getElementById('a12_3').value = 99; document.getElementById('a13_3').value = 98;
    document.getElementById('a21_3').value = 99; document.getElementById('a22_3').value = 100; document.getElementById('a23_3').value = 99;
    document.getElementById('a31_3').value = 98; document.getElementById('a32_3').value = 99; document.getElementById('a33_3').value = 100;
    document.getElementById('b1_3').value = 10000; document.getElementById('b2_3').value = 10000; document.getElementById('b3_3').value = 10000;
    document.getElementById('x01_3').value = 0; document.getElementById('x02_3').value = 0; document.getElementById('x03_3').value = 0;
    document.getElementById('tol_3').value = 1e-10; document.getElementById('maxIter_3').value = 100;
    resolverCaso3();
}

window.onload = function () {
    console.log('🎯 GC Precondicionado - Suñagua (2020) cargado');
    resolverCaso1();
    setTimeout(() => { resolverCaso2(); resolverCaso3(); }, 800);
};

let resizeTimeout;
window.onresize = function () {
    clearTimeout(resizeTimeout);
    resizeTimeout = setTimeout(() => {
        const activeTab = document.querySelector('.tab-content.active');
        if (activeTab) {
            if (activeTab.id === 'caso1') resolverCaso1();
            if (activeTab.id === 'caso2') resolverCaso2();
            if (activeTab.id === 'caso3') resolverCaso3();
        }
    }, 400);
};