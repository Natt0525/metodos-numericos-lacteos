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
// FORMATEAR MATRIZ PARA DISPLAY
// =====================================================
function formatMatrix(M, precision) {
    if (!M) return 'Error';
    precision = precision || 3;
    let rows = M.length;
    let cols = M[0].length;
    let ancho = precision + 6;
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
// CLONAR MATRIZ
// =====================================================
function clonarMatriz(A) {
    return A.map(fila => [...fila]);
}

// =====================================================
// FACTORIZACIÓN LU CON PIVOTEO PARCIAL
// =====================================================
function luDecomposition(A) {
    let n = A.length;
    let L = Array.from({ length: n }, (_, i) =>
        Array.from({ length: n }, (_, j) => (i === j ? 1 : 0))
    );
    let U = clonarMatriz(A);
    let P = Array.from({ length: n }, (_, i) =>
        Array.from({ length: n }, (_, j) => (i === j ? 1 : 0))
    );

    for (let k = 0; k < n; k++) {
        let maxRow = k;
        let maxVal = Math.abs(U[k][k]);
        for (let i = k + 1; i < n; i++) {
            if (Math.abs(U[i][k]) > maxVal) {
                maxVal = Math.abs(U[i][k]);
                maxRow = i;
            }
        }
        if (maxRow !== k) {
            [U[k], U[maxRow]] = [U[maxRow], U[k]];
            [P[k], P[maxRow]] = [P[maxRow], P[k]];
            if (k > 0) {
                for (let j = 0; j < k; j++) {
                    [L[k][j], L[maxRow][j]] = [L[maxRow][j], L[k][j]];
                }
            }
        }
        if (Math.abs(U[k][k]) < 1e-14) continue;
        for (let i = k + 1; i < n; i++) {
            L[i][k] = U[i][k] / U[k][k];
            for (let j = k; j < n; j++) {
                U[i][j] -= L[i][k] * U[k][j];
            }
        }
    }
    return { L, U, P };
}

function multiplicarMatrizVector(P, B) {
    let n = P.length;
    let result = new Array(n).fill(0);
    for (let i = 0; i < n; i++)
        for (let j = 0; j < n; j++)
            result[i] += P[i][j] * B[j];
    return result;
}

function forwardSubstitution(L, Pb) {
    let n = L.length;
    let y = new Array(n).fill(0);
    for (let i = 0; i < n; i++) {
        let sum = 0;
        for (let j = 0; j < i; j++) sum += L[i][j] * y[j];
        y[i] = (Pb[i] - sum) / L[i][i];
    }
    return y;
}

function backSubstitution(U, y) {
    let n = U.length;
    let x = new Array(n).fill(0);
    for (let i = n - 1; i >= 0; i--) {
        let sum = 0;
        for (let j = i + 1; j < n; j++) sum += U[i][j] * x[j];
        x[i] = (y[i] - sum) / U[i][i];
    }
    return x;
}

function resolverSistema(A, B) {
    let { L, U, P } = luDecomposition(A);
    let Pb = multiplicarMatrizVector(P, B);
    let y = forwardSubstitution(L, Pb);
    let x = backSubstitution(U, y);
    return { L, U, P, x, y };
}

// =====================================================
// CÁLCULO DEL NÚMERO DE CONDICIÓN (norma infinito)
// =====================================================
function numeroCondicion(A) {
    try {
        let n = A.length;
        let aug = A.map((fila, i) => {
            let identidad = Array.from({ length: n }, (_, j) => (i === j ? 1 : 0));
            return [...fila, ...identidad];
        });
        for (let k = 0; k < n; k++) {
            let maxRow = k;
            let maxVal = Math.abs(aug[k][k]);
            for (let i = k + 1; i < n; i++) {
                if (Math.abs(aug[i][k]) > maxVal) {
                    maxVal = Math.abs(aug[i][k]);
                    maxRow = i;
                }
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
// RESOLUCIÓN Y VISUALIZACIÓN
// =====================================================
function resolverYMostrar(casoNum, plotId, esPerturbado = false) {
    let errorDiv = document.getElementById('error' + casoNum);
    errorDiv.classList.remove('show');
    errorDiv.textContent = '';

    try {
        let A = [
            [
                parseFloat(document.getElementById('a11_' + casoNum).value),
                parseFloat(document.getElementById('a12_' + casoNum).value),
                parseFloat(document.getElementById('a13_' + casoNum).value)
            ],
            [
                parseFloat(document.getElementById('a21_' + casoNum).value),
                parseFloat(document.getElementById('a22_' + casoNum).value),
                parseFloat(document.getElementById('a23_' + casoNum).value)
            ],
            [
                parseFloat(document.getElementById('a31_' + casoNum).value),
                parseFloat(document.getElementById('a32_' + casoNum).value),
                parseFloat(document.getElementById('a33_' + casoNum).value)
            ]
        ];
        let B = [
            parseFloat(document.getElementById('b1_' + casoNum).value),
            parseFloat(document.getElementById('b2_' + casoNum).value),
            parseFloat(document.getElementById('b3_' + casoNum).value)
        ];

        for (let i = 0; i < 3; i++)
            for (let j = 0; j < 3; j++)
                if (isNaN(A[i][j])) throw new Error('Valor inválido en A[' + (i + 1) + '][' + (j + 1) + ']');
        for (let i = 0; i < 3; i++)
            if (isNaN(B[i])) throw new Error('Valor inválido en B[' + (i + 1) + ']');

        let det = A[0][0] * (A[1][1] * A[2][2] - A[1][2] * A[2][1]) -
            A[0][1] * (A[1][0] * A[2][2] - A[1][2] * A[2][0]) +
            A[0][2] * (A[1][0] * A[2][1] - A[1][1] * A[2][0]);

        let resultado = resolverSistema(A, B);
        let x = resultado.x;
        let L = resultado.L;
        let U = resultado.U;
        let P = resultado.P;
        let cond = numeroCondicion(A);

        document.getElementById('matrizA' + casoNum).textContent = formatMatrix(A, 4);
        document.getElementById('matrizB' + casoNum).textContent = formatVector(B, 4);

        // Indicador de condición
        let condHTML = '';
        if (Math.abs(det) < 1e-12) {
            condHTML += '<div class="condition-indicator cond-danger">⚠️ DETERMINANTE ≈ ' +
                det.toExponential(2) + ' — Matriz CASI SINGULAR</div>';
        }
        if (cond === Infinity) {
            condHTML += '<div class="condition-indicator cond-danger">🚨 Número de Condición κ(A) = ∞ — Sistema SINGULAR</div>';
        } else if (cond < 100) {
            condHTML += '<div class="condition-indicator cond-good">✅ Número de Condición κ(A) ≈ ' +
                cond.toFixed(1) + ' — Sistema BIEN CONDICIONADO</div>';
        } else if (cond < 10000) {
            condHTML += '<div class="condition-indicator cond-warning">⚠️ Número de Condición κ(A) ≈ ' +
                cond.toFixed(1) + ' — Sistema MODERADAMENTE CONDICIONADO</div>';
        } else {
            condHTML += '<div class="condition-indicator cond-danger">🚨 Número de Condición κ(A) ≈ ' +
                cond.toExponential(2) + ' — Sistema MAL CONDICIONADO. Pequeños errores se amplifican enormemente.</div>';
        }
        document.getElementById('condicion' + casoNum).innerHTML = condHTML;

        document.getElementById('matrizL' + casoNum).textContent = formatMatrix(L, 4);
        document.getElementById('matrizU' + casoNum).textContent = formatMatrix(U, 4);
        document.getElementById('matrizP' + casoNum).textContent = formatMatrix(P, 1);

        // Caja de solución
        let hayNegativos = x.some(v => v < -0.01);
        let solHTML = '<div class="solution-box"';
        if (esPerturbado || hayNegativos)
            solHTML += ' style="background:linear-gradient(135deg,#c0392b,#e74c3c);"';
        solHTML += '><h3>' +
            (esPerturbado ? '⛔ Solución con Perturbación' :
                (hayNegativos ? '⚠️ Solución Numérica (Inestable)' : '✅ Solución del Sistema')) +
            '</h3>';
        solHTML += '<p class="values">x₁ = ' + x[0].toFixed(4) +
            ' L | x₂ = ' + x[1].toFixed(4) +
            ' L | x₃ = ' + x[2].toFixed(4) + ' L</p>';
        if (hayNegativos)
            solHTML += '<p style="color:#ffeaa7;font-weight:bold;">⚠️ ¡ALERTA! Valores NEGATIVOS: físicamente IMPOSIBLE en la planta real.</p>';
        if (cond > 10000)
            solHTML += '<p style="color:#ffeaa7;">⚠️ Esta solución es <strong>numéricamente inestable</strong>. No se puede confiar en ella para la operación real.</p>';
        solHTML += '</div>';
        document.getElementById('solucion' + casoNum).innerHTML = solHTML;

        // Verificación A·X = B
        let Ax = [0, 0, 0];
        for (let i = 0; i < 3; i++)
            for (let j = 0; j < 3; j++)
                Ax[i] += A[i][j] * x[j];
        let verHTML = '<div class="verification-box"><h4>✔️ Verificación A·X = B</h4>';
        for (let i = 0; i < 3; i++) {
            let delta = Math.abs(Ax[i] - B[i]);
            verHTML += '<p>A·X' + (i + 1) + ' = ' + Ax[i].toFixed(6) +
                ' ≈ B' + (i + 1) + ' = ' + B[i].toFixed(6) +
                ' (Δ = ' + delta.toFixed(6) + ')</p>';
        }
        verHTML += '</div>';
        document.getElementById('verificacion' + casoNum).innerHTML = verHTML;

        graficarCaso(plotId, A, B, x, casoNum);

    } catch (e) {
        console.error('Error en caso ' + casoNum + ':', e);
        errorDiv.textContent = '❌ Error: ' + e.message;
        errorDiv.classList.add('show');
    }
}

// =====================================================
// GRAFICAR PLANOS 3D
// =====================================================
function graficarCaso(plotId, A, B, x, casoNum) {
    let cx = x[0] || 5000;
    let cy = x[1] || 5000;
    let cz = x[2] || 5000;

    let margen = casoNum === 3 ? 8000 : 6000;
    let xMin = Math.max(0, cx - margen);
    let xMax = cx + margen;
    let yMin = Math.max(0, cy - margen);
    let yMax = cy + margen;
    let zMin = Math.max(0, cz - margen);
    let zMax = cz + margen;

    if (casoNum === 3) {
        xMin = -2000; xMax = 12000;
        yMin = -2000; yMax = 12000;
        zMin = -2000; zMax = 12000;
    }

    let numPuntos = 30;
    let xVals = [];
    let yVals = [];
    for (let i = 0; i <= numPuntos; i++) {
        xVals.push(xMin + (i / numPuntos) * (xMax - xMin));
        yVals.push(yMin + (i / numPuntos) * (yMax - yMin));
    }

    function zPlano(i) {
        return xVals.map(xi =>
            yVals.map(yi => {
                if (Math.abs(A[i][2]) < 1e-12) return NaN;
                let z = (B[i] - A[i][0] * xi - A[i][1] * yi) / A[i][2];
                if (z < zMin - margen || z > zMax + margen) return NaN;
                return z;
            })
        );
    }

    let colorscales = ['Reds', 'Greens', 'Blues'];
    if (casoNum === 3) colorscales = ['Oranges', 'Purples', 'Teal'];
    let nombres = ['Plano 1: Volumen', 'Plano 2: Grasa', 'Plano 3: Logística'];

    let traces = [];
    for (let i = 0; i < 3; i++) {
        traces.push({
            type: 'surface',
            x: xVals,
            y: yVals,
            z: zPlano(i),
            name: nombres[i],
            colorscale: colorscales[i],
            opacity: 0.65,
            showscale: false,
            lighting: { ambient: 0.8, diffuse: 0.6, specular: 0.3, roughness: 0.5 },
            lightposition: { x: 100, y: 200, z: 300 }
        });
    }

    if (x && !x.some(v => isNaN(v) || !isFinite(v))) {
        traces.push({
            type: 'scatter3d',
            x: [x[0]], y: [x[1]], z: [x[2]],
            mode: 'markers+text',
            marker: {
                size: 14, color: '#ff0000', symbol: 'circle',
                line: { color: '#8b0000', width: 2 }, opacity: 1
            },
            text: ['<b>Solución</b><br>(' + x[0].toFixed(0) + ', ' + x[1].toFixed(0) + ', ' + x[2].toFixed(0) + ')'],
            textposition: 'top center',
            textfont: { size: 13, color: '#000000', family: 'Arial' },
            hoverinfo: 'text',
            name: 'Punto Solución'
        });
    }

    let titulo = casoNum === 1
        ? 'Caso I: Tres planos intersectándose en un punto único (Sistema Bien Condicionado)'
        : casoNum === 2
            ? 'Caso II: Planos intersectándose bajo condiciones de estrés'
            : 'Caso III: Planos CASI PARALELOS - Intersección inestable (Sistema Mal Condicionado)';

    let layout = {
        title: {
            text: titulo,
            font: { size: 16, family: 'Arial', color: '#2c3e50' },
            y: 0.98
        },
        scene: {
            xaxis: { title: 'x₁ = Pucarani (Litros)', range: [xMin, xMax], gridcolor: '#e0e0e0', zerolinecolor: '#999' },
            yaxis: { title: 'x₂ = Achacachi (Litros)', range: [yMin, yMax], gridcolor: '#e0e0e0', zerolinecolor: '#999' },
            zaxis: { title: 'x₃ = J. de Machaca (Litros)', range: [zMin, zMax], gridcolor: '#e0e0e0', zerolinecolor: '#999' },
            camera: { eye: { x: 1.3, y: 1.3, z: 1.0 }, center: { x: 0, y: 0, z: -0.2 } },
            aspectmode: 'cube',
            bgcolor: '#fafafa'
        },
        legend: {
            x: 0.75, y: 0.95,
            bgcolor: 'rgba(255,255,255,0.9)',
            bordercolor: '#ccc', borderwidth: 1,
            font: { size: 11 }
        },
        margin: { l: 10, r: 10, t: 60, b: 10 },
        paper_bgcolor: 'white'
    };

    if (casoNum === 3) {
        layout.annotations = [{
            text: '⚠️ PLANOS CASI PARALELOS: Pequeños cambios = Grandes errores',
            x: 0.5, y: 1.06,
            xref: 'paper', yref: 'paper',
            showarrow: false,
            font: { size: 14, color: '#c0392b', family: 'Arial', weight: 'bold' },
            bgcolor: '#fdecea', borderpad: 8
        }];
    }

    let config = {
        responsive: true,
        displayModeBar: true,
        modeBarButtonsToRemove: ['sendDataToCloud', 'lasso2d', 'select2d'],
        displaylogo: false,
        toImageButtonOptions: { format: 'png', filename: 'plano_caso_' + casoNum }
    };

    Plotly.react(plotId, traces, layout, config);
}

// =====================================================
// FUNCIONES ESPECÍFICAS POR CASO
// =====================================================
function resolverCaso1() { resolverYMostrar(1, 'plot1'); }
function resolverCaso2() { resolverYMostrar(2, 'plot2'); }
function resolverCaso3() { resolverYMostrar(3, 'plot3'); }

function resetCaso1() {
    document.getElementById('a11_1').value = 1;
    document.getElementById('a12_1').value = 1;
    document.getElementById('a13_1').value = 1;
    document.getElementById('a21_1').value = 0.032;
    document.getElementById('a22_1').value = 0.030;
    document.getElementById('a23_1').value = 0.038;
    document.getElementById('a31_1').value = 0.50;
    document.getElementById('a32_1').value = 0.90;
    document.getElementById('a33_1').value = 1.20;
    document.getElementById('b1_1').value = 10000;
    document.getElementById('b2_1').value = 340;
    document.getElementById('b3_1').value = 8000;
    resolverCaso1();
}

function resetCaso2() {
    document.getElementById('a11_2').value = 1;
    document.getElementById('a12_2').value = 1;
    document.getElementById('a13_2').value = 1;
    document.getElementById('a21_2').value = 0.035;
    document.getElementById('a22_2').value = 0.032;
    document.getElementById('a23_2').value = 0.040;
    document.getElementById('a31_2').value = 1.50;
    document.getElementById('a32_2').value = 2.00;
    document.getElementById('a33_2').value = 3.50;
    document.getElementById('b1_2').value = 15000;
    document.getElementById('b2_2').value = 510;
    document.getElementById('b3_2').value = 30000;
    resolverCaso2();
}

function resetCaso3() {
    document.getElementById('a11_3').value = 1;
    document.getElementById('a12_3').value = 1;
    document.getElementById('a13_3').value = 1;
    document.getElementById('a21_3').value = 0.0340;
    document.getElementById('a22_3').value = 0.0341;
    document.getElementById('a23_3').value = 0.0339;
    document.getElementById('a31_3').value = 0.500;
    document.getElementById('a32_3').value = 0.499;
    document.getElementById('a33_3').value = 0.501;
    document.getElementById('b1_3').value = 10000;
    document.getElementById('b2_3').value = 340;
    document.getElementById('b3_3').value = 5000;
    resolverCaso3();
}

function perturbarCaso3() {
    let b3input = document.getElementById('b3_3');
    let valorOriginal = parseFloat(b3input.value);
    b3input.value = (valorOriginal + 0.05).toFixed(4);
    resolverYMostrar(3, 'plot3', true);
    setTimeout(() => { b3input.value = valorOriginal.toFixed(4); }, 100);
}

// =====================================================
// INICIALIZAR
// =====================================================
window.onload = function () {
    console.log('🚀 Inicializando página...');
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
        const activeTab = document.querySelector('.tab-content.active');
        if (activeTab) {
            if (activeTab.id === 'caso1') resolverCaso1();
            if (activeTab.id === 'caso2') resolverCaso2();
            if (activeTab.id === 'caso3') resolverCaso3();
        }
    }, 400);
};

console.log('✅ Script cargado - Versión con planos corregidos');
