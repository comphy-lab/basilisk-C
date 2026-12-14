/**
# Signed Distance Function for Metropolitan France

An 83-vertex mainland polygon and a 12-vertex Corsica polygon in
$(\text{lon}, \text{lat})$ are projected onto the dimensionless plane
$(x, y)$ and converted to a signed distance $d(x, y)$ (negative inside,
positive outside). */

static const int N_FR = 83;
static const double FR_LON[83] = {
  -4.73, -4.78, -4.55, -4.00, -3.55, -3.05, -2.75, -2.02, -1.55, -1.58,
  -1.88, -1.62, -1.25, -1.20, -0.75, -0.25,  0.12,  0.35,  1.08,  1.55,
   1.58,  1.65,  2.38,  2.55,  2.60,  3.15,  3.70,  4.15,  4.75,  4.88,
   5.38,  5.82,  6.36,  6.65,  7.10,  7.65,  8.23,  7.80,  7.58,  7.56,
   7.10,  6.95,  6.50,  6.12,  5.96,  6.25,  6.80,  6.87,  7.12,  6.72,
   6.95,  6.90,  7.45,  7.67,  7.50,  7.05,  6.68,  6.15,  5.45,  4.85,
   4.10,  3.55,  3.05,  3.17,  2.55,  1.80,  1.45,  0.70,  0.00, -0.65,
  -1.20, -1.78, -1.42, -1.28, -1.08, -1.15, -1.78, -2.15, -2.22, -2.95,
  -3.45, -4.15, -4.42
};
static const double FR_LAT[83] = {
  48.04, 48.38, 48.55, 48.72, 48.83, 48.87, 48.55, 48.65, 48.63, 49.10,
  49.68, 49.66, 49.58, 49.35, 49.35, 49.28, 49.49, 49.76, 49.93, 50.20,
  50.65, 50.88, 51.05, 51.08, 50.82, 50.75, 50.45, 50.28, 50.15, 49.85,
  49.65, 49.55, 49.47, 49.22, 49.15, 49.05, 48.97, 48.58, 48.05, 47.59,
  47.45, 47.25, 47.02, 46.60, 46.20, 46.38, 46.39, 45.84, 45.45, 45.10,
  44.70, 44.35, 44.10, 43.95, 43.78, 43.55, 43.25, 43.05, 43.22, 43.35,
  43.55, 43.30, 42.95, 42.44, 42.38, 42.50, 42.60, 42.78, 42.68, 42.90,
  43.05, 43.37, 43.75, 44.55, 45.55, 46.15, 46.50, 47.00, 47.28, 47.50,
  47.72, 47.80, 47.92
};

static const int N_CO = 12;
static const double CO_LON[12] = {
  9.40, 9.47, 9.56, 9.42, 9.32, 9.16, 8.86, 8.63, 8.58, 8.72, 9.18, 9.34
};
static const double CO_LAT[12] = {
  43.00, 42.70, 42.20, 41.85, 41.58, 41.38, 41.62, 41.92, 42.25, 42.56, 42.70, 42.96
};

static double sdf_poly (double x, double y, int n,
                        const double * lon, const double * lat)
{
  const double lon0 = 2.40, lat0 = 46.20;
  const double c_lat = 0.68835;
  const double scale = 0.94;

  double d2min = 1e30;
  bool inside = false;
  for (int i = 0, j = n - 1; i < n; j = i++) {
    double xi = (lon[i] - lon0)*c_lat*scale;
    double yi = (lat[i] - lat0)*scale;
    double xj = (lon[j] - lon0)*c_lat*scale;
    double yj = (lat[j] - lat0)*scale;

    if (((yi > y) != (yj > y)) &&
        (x < (xj - xi)*(y - yi)/(yj - yi + 1e-30) + xi))
      inside = !inside;

    double dx = xi - xj, dy = yi - yj;
    double l2 = dx*dx + dy*dy;
    double s = l2 > 0. ? clamp (((x - xj)*dx + (y - yj)*dy)/l2, 0., 1.) : 0.;
    double px = xj + s*dx - x, py = yj + s*dy - y;
    double d2 = px*px + py*py;
    if (d2 < d2min) d2min = d2;
  }
  double d = sqrt (d2min);
  return inside ? -d : d;
}

static double sdf_france (double x, double y)
{
  return min (sdf_poly (x, y, N_FR, FR_LON, FR_LAT),
              sdf_poly (x, y, N_CO, CO_LON, CO_LAT));
}
