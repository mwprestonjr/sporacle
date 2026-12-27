/* Flow routing for the topographic wetness index and the riparian layers (R/layers.R: topographic_wetness,
 * riparian_terrain). Plain C (R's C++ link step fails in the conda R on Windows), called with .Call.
 *
 * Depression filling: Priority-Flood+epsilon (Barnes, Lehman & Mulla 2014, Computers & Geosciences
 * 62:117-127): flood inwards from the outlets (cells on the raster edge or next to a missing cell, e.g. sea),
 * always from the lowest cell reached so far. A cell no higher than the cell it is reached from lies in a
 * depression or flat and is raised epsilon above it, so every cell has a downhill path to an outlet and D8
 * flow directions route water across former pits and flats instead of stopping there.
 *
 * Flow: each cell drains to its steepest-descent neighbour (D8) on the filled elevations; cells with no lower
 * neighbour are outlets. Quantities are accumulated downstream in topological order (Kahn), so results do not
 * depend on processing order. dx, dy: cell width and height (m) by row; cell area = dx * dy. */
#include <R.h>
#include <Rinternals.h>
#include <math.h>
#include <stdlib.h>

static const int dr[8] = {-1, -1, -1, 0, 0, 1, 1, 1};
static const int dc[8] = {-1, 0, 1, -1, 1, -1, 0, 1};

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

static void check_size(R_xlen_t n, int nrow, int ncol) {
	if (n != (R_xlen_t) nrow * ncol) error("raster has %.0f values, expected nrow * ncol", (double) n);
	if (n >= 2147483647) error("too many cells for the flow routines");
}

/* Fill depressions of z (row-major, NAN for missing cells) in place */
static void fill_depressions(double *z, int nrow, int ncol, double epsilon) {
	const R_xlen_t n = (R_xlen_t) nrow * ncol;
	char *closed = (char *) calloc(n, 1);
	if (!closed) error("out of memory in priority_flood");
	R_xlen_t *pit = NULL, pit_head = 0, pit_tail = 0, pit_cap = 0; /* FIFO of raised cells; reset when empty */
	Heap open = {NULL, 0, 0};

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
}

/* D8 flow direction (index into dr/dc, -1 = outlet or missing) and number of inflowing neighbours */
static void d8_directions(const double *z, int nrow, int ncol, const double *dx, const double *dy,
		signed char *dir, unsigned char *indegree) {
	for (int r = 0; r < nrow; r++) {
		double dist[8];
		for (int k = 0; k < 8; k++) dist[k] = dr[k] == 0 ? dx[r] : dc[k] == 0 ? dy[r] : sqrt(dx[r] * dx[r] + dy[r] * dy[r]);
		for (int c = 0; c < ncol; c++) {
			R_xlen_t i = (R_xlen_t) r * ncol + c;
			dir[i] = -1;
			if (ISNAN(z[i])) continue;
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
}

static R_xlen_t downstream(R_xlen_t i, int ncol, signed char d) {
	return (R_xlen_t) (i / ncol + dr[d]) * ncol + i % ncol + dc[d];
}

/* Accumulate area (m2) and, if weight is not NULL, weight * area downstream. Fills order with the cells in
 * topological order (every cell before the cell it drains to) and returns their number. */
static R_xlen_t accumulate(const double *z, int nrow, int ncol, const double *dx, const double *dy,
		const signed char *dir, unsigned char *indegree, const double *weight, float *area, float *weighted, int *order) {
	const R_xlen_t n = (R_xlen_t) nrow * ncol;
	int *stack = (int *) malloc(n * sizeof(int));
	if (!stack) error("out of memory in the flow routines");
	R_xlen_t top = 0, count = 0;
	for (R_xlen_t i = 0; i < n; i++) {
		int r = (int) (i / ncol);
		area[i] = ISNAN(z[i]) ? 0 : (float) (dx[r] * dy[r]);
		if (weighted) weighted[i] = ISNAN(z[i]) || ISNAN(weight[i]) ? 0 : (float) (weight[i] * dx[r] * dy[r]);
		if (indegree[i] == 0 && !ISNAN(z[i])) stack[top++] = (int) i;
	}
	while (top > 0) {
		R_xlen_t i = stack[--top];
		if (order) order[count] = (int) i;
		count++;
		if (count % 10000000 == 0) R_CheckUserInterrupt();
		if (dir[i] < 0) continue;
		R_xlen_t j = downstream(i, ncol, dir[i]);
		area[j] += area[i];
		if (weighted) weighted[j] += weighted[i];
		if (--indegree[j] == 0) stack[top++] = (int) j;
	}
	free(stack);
	return count;
}

/* Filled elevations */
SEXP priority_flood(SEXP elevation, SEXP nrow_, SEXP ncol_, SEXP epsilon_) {
	const int nrow = asInteger(nrow_), ncol = asInteger(ncol_);
	check_size(XLENGTH(elevation), nrow, ncol);
	SEXP out = PROTECT(duplicate(coerceVector(elevation, REALSXP)));
	fill_depressions(REAL(out), nrow, ncol, asReal(epsilon_));
	UNPROTECT(1);
	return out;
}

/* Upslope area (m2) of each cell, including its own area, on filled elevations (priority_flood) */
SEXP d8_upslope_area(SEXP filled, SEXP nrow_, SEXP ncol_, SEXP dx_, SEXP dy_) {
	const int nrow = asInteger(nrow_), ncol = asInteger(ncol_);
	const R_xlen_t n = XLENGTH(filled);
	check_size(n, nrow, ncol);
	const double *z = REAL(filled);
	signed char *dir = (signed char *) malloc(n);
	unsigned char *indegree = (unsigned char *) calloc(n, 1);
	float *area = (float *) malloc(n * sizeof(float));
	if (!dir || !indegree || !area) error("out of memory in d8_upslope_area");
	d8_directions(z, nrow, ncol, REAL(dx_), REAL(dy_), dir, indegree);
	accumulate(z, nrow, ncol, REAL(dx_), REAL(dy_), dir, indegree, NULL, area, NULL, NULL);
	free(dir); free(indegree);
	SEXP out = PROTECT(allocVector(REALSXP, n));
	double *o = REAL(out);
	for (R_xlen_t i = 0; i < n; i++) o[i] = ISNAN(z[i]) ? NA_REAL : area[i];
	free(area);
	UNPROTECT(1);
	return out;
}

/* Riparian terrain layers. Stream cells are those with an upslope area of at least stream_min_area (m2).
 * Every other cell is linked to the stream cell its flow path first reaches. Returns a list of:
 *   hand        height above that stream cell (m; unfilled elevations, at least 0)
 *   stream_dist distance along the flow path to it (m)
 *   stream_area its upslope area (m2): the size of the stream
 *   upstream    its upslope weighted mean of weight (e.g. tree cover): what the stream's catchment holds
 * NA for missing cells and for cells whose flow leaves the raster before reaching a stream.
 * Memory: about 30 bytes per cell besides the inputs and the four results. */
SEXP riparian_terrain(SEXP elevation, SEXP nrow_, SEXP ncol_, SEXP dx_, SEXP dy_, SEXP epsilon_,
		SEXP weight_, SEXP stream_min_area_) {
	const int nrow = asInteger(nrow_), ncol = asInteger(ncol_);
	const R_xlen_t n = XLENGTH(elevation);
	check_size(n, nrow, ncol);
	if (XLENGTH(weight_) != n) error("weight must have one value per cell");
	const double *z0 = REAL(elevation), *dx = REAL(dx_), *dy = REAL(dy_), *weight = REAL(weight_);
	const double stream_min_area = asReal(stream_min_area_);

	signed char *dir = (signed char *) malloc(n);
	unsigned char *indegree = (unsigned char *) calloc(n, 1);
	if (!dir || !indegree) error("out of memory in riparian_terrain");
	{
		double *z = (double *) malloc(n * sizeof(double));
		if (!z) error("out of memory in riparian_terrain");
		for (R_xlen_t i = 0; i < n; i++) z[i] = z0[i];
		fill_depressions(z, nrow, ncol, asReal(epsilon_));
		d8_directions(z, nrow, ncol, dx, dy, dir, indegree);
		free(z);
	}
	float *area = (float *) malloc(n * sizeof(float)), *weighted = (float *) malloc(n * sizeof(float));
	int *order = (int *) malloc(n * sizeof(int));
	if (!area || !weighted || !order) error("out of memory in riparian_terrain");
	R_xlen_t count = accumulate(z0, nrow, ncol, dx, dy, dir, indegree, weight, area, weighted, order);
	free(indegree);

	/* Downstream cells first: each cell takes its stream cell and distance from the cell it drains to */
	int *target = (int *) malloc(n * sizeof(int));
	float *dist = (float *) malloc(n * sizeof(float));
	if (!target || !dist) error("out of memory in riparian_terrain");
	for (R_xlen_t i = 0; i < n; i++) { target[i] = -1; dist[i] = 0; }
	for (R_xlen_t k = count - 1; k >= 0; k--) {
		R_xlen_t i = order[k];
		if (area[i] >= stream_min_area) { target[i] = (int) i; dist[i] = 0; continue; }
		if (dir[i] < 0) continue; /* outlet before any stream */
		R_xlen_t j = downstream(i, ncol, dir[i]);
		if (target[j] < 0) continue;
		int r = (int) (i / ncol);
		double step = dr[dir[i]] == 0 ? dx[r] : dc[dir[i]] == 0 ? dy[r] : sqrt(dx[r] * dx[r] + dy[r] * dy[r]);
		target[i] = target[j];
		dist[i] = dist[j] + (float) step;
	}
	free(order); free(dir);

	SEXP hand = PROTECT(allocVector(REALSXP, n)), stream_dist = PROTECT(allocVector(REALSXP, n));
	SEXP stream_area = PROTECT(allocVector(REALSXP, n)), upstream = PROTECT(allocVector(REALSXP, n));
	double *h = REAL(hand), *d = REAL(stream_dist), *a = REAL(stream_area), *u = REAL(upstream);
	for (R_xlen_t i = 0; i < n; i++) {
		int t = target[i];
		if (ISNAN(z0[i]) || t < 0) { h[i] = d[i] = a[i] = u[i] = NA_REAL; continue; }
		double above = z0[i] - z0[t];
		h[i] = above > 0 ? above : 0;
		d[i] = dist[i];
		a[i] = area[t];
		u[i] = weighted[t] / area[t];
	}
	free(target); free(dist); free(area); free(weighted);
	SEXP out = PROTECT(allocVector(VECSXP, 4)), names = PROTECT(allocVector(STRSXP, 4));
	SET_VECTOR_ELT(out, 0, hand); SET_VECTOR_ELT(out, 1, stream_dist);
	SET_VECTOR_ELT(out, 2, stream_area); SET_VECTOR_ELT(out, 3, upstream);
	SET_STRING_ELT(names, 0, mkChar("hand")); SET_STRING_ELT(names, 1, mkChar("stream_dist"));
	SET_STRING_ELT(names, 2, mkChar("stream_area")); SET_STRING_ELT(names, 3, mkChar("upstream"));
	setAttrib(out, R_NamesSymbol, names);
	UNPROTECT(6);
	return out;
}
