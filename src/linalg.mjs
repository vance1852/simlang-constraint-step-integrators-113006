// 纯标准库稠密线性代数：向量/矩阵工具与带容差选主元的 KKT 求解。
// KKT 形如 [ A  B^T ] [x] = [b]
//          [ B  C   ] [λ]   [d]
// 约束动力学里 A 通常是质量阵（对称正定），B 为约束雅可比，C 常为零。

export function zeros(n) {
  return new Array(n).fill(0);
}

export function vadd(a, b) {
  const n = a.length;
  const r = new Array(n);
  for (let i = 0; i < n; i++) r[i] = a[i] + b[i];
  return r;
}

export function vsub(a, b) {
  const n = a.length;
  const r = new Array(n);
  for (let i = 0; i < n; i++) r[i] = a[i] - b[i];
  return r;
}

export function vscale(a, s) {
  return a.map(x => x * s);
}

export function vdot(a, b) {
  let s = 0;
  for (let i = 0; i < a.length; i++) s += a[i] * b[i];
  return s;
}

export function vnorm(a) {
  return Math.sqrt(vdot(a, a));
}

export function vmax(a) {
  let m = 0;
  for (const x of a) m = Math.max(m, Math.abs(x));
  return m;
}

export function matZeros(n, m) {
  return Array.from({ length: n }, () => new Array(m).fill(0));
}

export function matMat(A, B) {
  const n = A.length;
  const k = B.length;
  const m = B[0].length;
  const C = matZeros(n, m);
  for (let i = 0; i < n; i++) {
    for (let p = 0; p < k; p++) {
      const a = A[i][p];
      if (a === 0) continue;
      const rowB = B[p];
      const rowC = C[i];
      for (let j = 0; j < m; j++) rowC[j] += a * rowB[j];
    }
  }
  return C;
}

export function matVec(A, x) {
  const n = A.length;
  const r = new Array(n);
  for (let i = 0; i < n; i++) {
    let s = 0;
    const row = A[i];
    for (let j = 0; j < x.length; j++) s += row[j] * x[j];
    r[i] = s;
  }
  return r;
}

export function transpose(A) {
  const n = A.length;
  const m = A[0].length;
  const T = matZeros(m, n);
  for (let i = 0; i < n; i++) for (let j = 0; j < m; j++) T[j][i] = A[i][j];
  return T;
}

// 对称正定阵的 Cholesky 分解，失败（非正定）时返回 null。
export function cholesky(A) {
  const n = A.length;
  const L = matZeros(n, n);
  for (let i = 0; i < n; i++) {
    for (let j = 0; j <= i; j++) {
      let s = A[i][j];
      for (let k = 0; k < j; k++) s -= L[i][k] * L[j][k];
      if (i === j) {
        if (s <= 1e-14) return null;
        L[i][j] = Math.sqrt(s);
      } else {
        L[i][j] = s / L[j][j];
      }
    }
  }
  return L;
}

function solveLower(L, b) {
  const n = L.length;
  const y = new Array(n);
  for (let i = 0; i < n; i++) {
    let s = b[i];
    for (let j = 0; j < i; j++) s -= L[i][j] * y[j];
    y[i] = s / L[i][i];
  }
  return y;
}

function solveUpper(U, b) {
  const n = U.length;
  const x = new Array(n);
  for (let i = n - 1; i >= 0; i--) {
    let s = b[i];
    for (let j = i + 1; j < n; j++) s -= U[i][j] * x[j];
    x[i] = s / U[i][i];
  }
  return x;
}

// SPD 求解；质量阵恒定时可复用分解结果。
export function solveSPD(A, b) {
  const L = cholesky(A);
  if (!L) throw new Error('矩阵非正定，无法 Cholesky 求解');
  return solveUpper(transpose(L), solveLower(L, b));
}

// 通用带部分选主元的高斯消元，用于 KKT 这类不定对称阵。
// 返回解向量与奇异标志（奇异时给出最小二乘意义下的可行解）。
export function solveLinear(K, rhs, pivotTol = 1e-11) {
  const n = K.length;
  const M = K.map((row, i) => [...row, rhs[i]]);
  const pivots = [];
  for (let col = 0; col < n; col++) {
    let pivot = col;
    let best = Math.abs(M[col][col]);
    for (let row = col + 1; row < n; row++) {
      const v = Math.abs(M[row][col]);
      if (v > best) {
        best = v;
        pivot = row;
      }
    }
    const scale = col === 0 ? 1 : Math.max(1, ...M[col].slice(0, n).map(Math.abs));
    if (best <= pivotTol * scale) {
      pivots.push(null); // 秩亏列：自由变量置零
      continue;
    }
    pivots.push(col);
    if (pivot !== col) {
      const tmp = M[col];
      M[col] = M[pivot];
      M[pivot] = tmp;
    }
    const piv = M[col][col];
    for (let row = 0; row < n; row++) {
      if (row === col) continue;
      const factor = M[row][col] / piv;
      if (factor === 0) continue;
      for (let j = col; j <= n; j++) M[row][j] -= factor * M[col][j];
    }
  }
  const x = new Array(n).fill(0);
  for (let col = 0; col < n; col++) {
    const pivotRow = pivots[col];
    if (pivotRow === null) continue;
    x[col] = M[pivotRow][n] / M[pivotRow][col];
  }
  const rank = pivots.filter(p => p !== null).length;
  return { x, singular: rank < n, rank };
}

// 一步组装并求解 KKT 系统：
//   M dx + J^T λ = g
//   J dx + C λ    = h
// 位置投影取 C=0、h=-Φ；速度投影取 h=-Jv。
export function solveKKT(M, J, g, h, C = null) {
  const n = M.length;
  const m = J.length;
  const size = n + m;
  const K = matZeros(size, size);
  const JT = transpose(J);
  for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) K[i][j] = M[i][j];
  for (let i = 0; i < n; i++) for (let r = 0; r < m; r++) K[i][n + r] = JT[i][r];
  for (let r = 0; r < m; r++) {
    for (let j = 0; j < n; j++) K[n + r][j] = J[r][j];
    if (C) for (let s = 0; s < m; s++) K[n + r][n + s] = C[r][s];
  }
  const rhs = [...g, ...h];
  const { x, singular, rank } = solveLinear(K, rhs);
  return { dx: x.slice(0, n), lambda: x.slice(n), singular, rank };
}
