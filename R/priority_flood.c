/* Flow routing for the topographic wetness index (R/layers.R: topographic_wetness).
 * Priority-Flood+epsilon (Barnes, Lehman & Mulla 2014, Computers & Geosciences 62:117-127):
 * flood inwards from the outlets (cells on the raster edge or next to a missing cell, e.g. sea),
 * always from the lowest cell reached so far. A cell no higher than the cell it is reached from lies in
 * a depression or flat and is raised epsilon above it, so every cell has a downhill path to an outlet
 * and D8 flow directions route water across former pits and flats instead of stopping there.
 * Plain C (R's C++ link step fails in the conda R on Windows). Called with .Call from R/layers.R. */
#include <R.h>
#include <Rinternals.h>
#include <math.h>
#include <stdlib.h>

typedef struct { double z; R_xlen_t i; } Cell;
typedef struct { Cell *a; R_xlen_t n, cap; } Heap; /* min-heap on z */

static void heap_push(Heap *h, double z, R_xlen_t i) {
	if (h->n == h->cap) {
		h->cap = h->cap ? 2 * h->cap : 1 << 16;
		h->a = (Cell *) realloc(h->a, h->cap * sizeof(Cell));
		if (!h->a) error("out of memory in priority_flood");
	}
	R_xlen_t k = h->n++;
	while (k > 0) {
		R_xlen_t p = (k - 1) / 2;
		if (h->a[p].z <= z) break;
		h->a[k] = h->a[p]; k = p;
	}
	h->a[k].z = z; h->a[k].i = i;
}

static R_xlen_t heap_pop(Heap *h) {
	R_xlen_t top = h->a[0].i;
	Cell last = h->a[--h->n];
	R_xlen_t k = 0;
	for (;;) {
		R_xlen_t c = 2 * k + 1;
		if (c >= h->n) break;
		if (c + 1 < h->n && h->a[c + 1].z < h->a[c].z) c++;
		if (last.z <= h->a[c].z) break;
		h->a[k] = h->a[c]; k = c;
	}
	if (h->n > 0) h->a[k] = last;
	return top;
}

/* elevation: row-major values, NA for missing cells */
SEXP priority_flood(SEXP elevation, SEXP nrow_, SEXP ncol_, SEXP epsilon_) {
	const int nrow = asInteger(nrow_), ncol = asInteger(ncol_);
	const double epsilon = asReal(epsilon_);
	const R_xlen_t n = XLENGTH(elevation);
	if (n != (R_xlen_t) nrow * ncol) error("elevation has %.0f values, expected nrow * ncol", (double) n);
	SEXP out = PROTECT(duplicate(coerceVector(elevation, REALSXP)));
	double *z = REAL(out);
	char *closed = (char *) calloc(n, 1);
	if (!closed) error("out of memory in priority_flood");
	R_xlen_t *pit = NULL, pit_head = 0, pit_tail = 0, pit_cap = 0; /* FIFO of raised cells; reset when empty */
	Heap open = {NULL, 0, 0};
	static const int dr[8] = {-1, -1, -1, 0, 0, 1, 1, 1};
	static const int dc[8] = {-1, 0, 1, -1, 1, -1, 0, 1};

	/* Outlets */
	for (int r = 0; r < nrow; r++) for (int c = 0; c < ncol; c++) {
		R_xlen_t i = (R_xlen_t) r * ncol + c;
		if (ISNAN(z[i])) { closed[i] = 1; continue; }
		int outlet = r == 0 || c == 0 || r == nrow - 1 || c == ncol - 1;
		for (int k = 0; k < 8 && !outlet; k++) outlet = ISNAN(z[(R_xlen_t) (r + dr[k]) * ncol + c + dc[k]]);
		if (outlet) { closed[i] = 1; heap_push(&open, z[i], i); }
	}

	R_xlen_t done = 0;
	while (open.n > 0 || pit_head < pit_tail) {
		if (pit_head == pit_tail) pit_head = pit_tail = 0;
		R_xlen_t i = pit_head < pit_tail ? pit[pit_head++] : heap_pop(&open);
		if (++done % 10000000 == 0) R_CheckUserInterrupt();
		int r = (int) (i / ncol), c = (int) (i % ncol);
		for (int k = 0; k < 8; k++) {
			int rr = r + dr[k], cc = c + dc[k];
			if (rr < 0 || cc < 0 || rr >= nrow || cc >= ncol) continue;
			R_xlen_t j = (R_xlen_t) rr * ncol + cc;
			if (closed[j]) continue;
			closed[j] = 1;
			if (z[j] <= z[i] + epsilon) {
				z[j] = z[i] + epsilon;
				if (pit_tail == pit_cap) {
					pit_cap = pit_cap ? 2 * pit_cap : 1 << 16;
					pit = (R_xlen_t *) realloc(pit, pit_cap * sizeof(R_xlen_t));
					if (!pit) error("out of memory in priority_flood");
				}
				pit[pit_tail++] = j;
			}
			else heap_push(&open, z[j], j);
		}
	}
	free(closed); free(pit); free(open.a);
	UNPROTECT(1);
	return out;
}

/* Upslope area (m2) of each cell, including its own area, by D8 flow on filled elevations (priority_flood):
 * each cell drains to its steepest-descent neighbour; cells with no lower neighbour are outlets. Areas are
 * accumulated downstream in topological order (Kahn), so the result does not depend on processing order.
 * dx, dy: cell width and height (m) by row; cell area = dx * dy. Memory: one byte per cell for the flow
 * direction, one for the in-degree, four for the stack and the result (float while accumulating). */
SEXP d8_upslope_area(SEXP filled, SEXP nrow_, SEXP ncol_, SEXP dx_, SEXP dy_) {
	const int nrow = asInteger(nrow_), ncol = asInteger(ncol_);
	const R_xlen_t n = XLENGTH(filled);
	if (n != (R_xlen_t) nrow * ncol) error("filled has %.0f values, expected nrow * ncol", (double) n);
	if (n >= 2147483647) error("too many cells for d8_upslope_area");
	const double *z = REAL(filled), *dx = REAL(dx_), *dy = REAL(dy_);
	static const int dr[8] = {-1, -1, -1, 0, 0, 1, 1, 1};
	static const int dc[8] = {-1, 0, 1, -1, 1, -1, 0, 1};
	signed char *dir = (signed char *) malloc(n);
	unsigned char *indegree = (unsigned char *) calloc(n, 1);
	float *area = (float *) malloc(n * sizeof(float));
	int *stack = (int *) malloc(n * sizeof(int));
	if (!dir || !indegree || !area || !stack) error("out of memory in d8_upslope_area");

	/* Flow directions and in-degrees */
	for (int r = 0; r < nrow; r++) {
		double dist[8];
		for (int k = 0; k < 8; k++) dist[k] = dr[k] == 0 ? dx[r] : dc[k] == 0 ? dy[r] : sqrt(dx[r] * dx[r] + dy[r] * dy[r]);
		for (int c = 0; c < ncol; c++) {
			R_xlen_t i = (R_xlen_t) r * ncol + c;
			dir[i] = -1;
			if (ISNAN(z[i])) { area[i] = 0; continue; }
			area[i] = (float) (dx[r] * dy[r]);
			double best = 0;
			for (int k = 0; k < 8; k++) {
				int rr = r + dr[k], cc = c + dc[k];
				if (rr < 0 || cc < 0 || rr >= nrow || cc >= ncol) continue;
				double zj = z[(R_xlen_t) rr * ncol + cc];
				if (ISNAN(zj)) continue;
				double drop = (z[i] - zj) / dist[k];
				if (drop > best) { best = drop; dir[i] = (signed char) k; }
			}
			if (dir[i] >= 0) indegree[(R_xlen_t) (r + dr[dir[i]]) * ncol + c + dc[dir[i]]]++;
		}
	}
	/* Accumulate from the sources (no inflow) downstream */
	R_xlen_t top = 0;
	for (R_xlen_t i = 0; i < n; i++) if (indegree[i] == 0 && !ISNAN(z[i])) stack[top++] = (int) i;
	R_xlen_t done = 0;
	while (top > 0) {
		R_xlen_t i = stack[--top];
		if (++done % 10000000 == 0) R_CheckUserInterrupt();
		if (dir[i] < 0) continue;
		R_xlen_t j = (R_xlen_t) (i / ncol + dr[dir[i]]) * ncol + i % ncol + dc[dir[i]];
		area[j] += area[i];
		if (--indegree[j] == 0) stack[top++] = (int) j;
	}
	free(dir); free(indegree); free(stack);
	SEXP out = PROTECT(allocVector(REALSXP, n));
	double *o = REAL(out);
	for (R_xlen_t i = 0; i < n; i++) o[i] = ISNAN(z[i]) ? NA_REAL : area[i];
	free(area);
	UNPROTECT(1);
	return out;
}
