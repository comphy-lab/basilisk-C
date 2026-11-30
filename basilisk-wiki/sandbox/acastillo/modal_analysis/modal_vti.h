/**
# Raw-Binary ParaView `.vti` (`VTKImageData`) Writer

Rank-0 writer shared by `pod_io.h` and `dmd_io.h`: writes a list of
`(name, double *)` arrays stored in Basilisk `(ix, iy, iz)` order into VTK
`x`-fastest `(iz, iy, ix)` raw binary `Float64` `PointData` with atomic
`tmp -> rename`.
*/

#ifndef MODAL_VTI_H
#define MODAL_VTI_H

static bool _modal_little_endian (void)
{
  uint16_t x = 1;
  return *(const uint8_t *)&x == 1;
}

static void _modal_vti_safe_name (const char * src, char * dst, size_t len)
{
  size_t i = 0;
  for (; i + 1 < len && src[i]; i++)
    dst[i] = (src[i] == '.') ? '_' : src[i];
  dst[i] = '\0';
}

static void modal_vti_write (const char * prefix,
                             int nx, int ny, int nz,
                             const coord box[2],
                             int n_arrays,
                             char * const * names,
                             const double * const * ptrs)
{
  if (n_arrays <= 0 || !prefix)
    return;

  size_t plen = strlen (prefix);
  char * path = qmalloc (plen + 16, char);
  char * tmp  = qmalloc (plen + 20, char);
  snprintf (path, plen + 16, "%s.vti", prefix);
  snprintf (tmp,  plen + 20, "%s.tmp.vti", prefix);

  FILE * fp = fopen (tmp, "wb");
  if (!fp) {
    free (path); free (tmp);
    return;
  }

  size_t plane = (size_t)nx*(size_t)ny*(size_t)nz;
  uint64_t nbytes = (uint64_t)plane*sizeof (double);
  uint64_t stride = 8 + nbytes;

  double sx = (nx > 1) ? (box[1].x - box[0].x)/(double)nx : 1.;
  double sy = (ny > 1) ? (box[1].y - box[0].y)/(double)ny : 1.;
  double sz = (nz > 1) ? (box[1].z - box[0].z)/(double)nz : 1.;
  double ox = (nx > 1) ? box[0].x + 0.5*sx : box[0].x;
  double oy = (ny > 1) ? box[0].y + 0.5*sy : box[0].y;
  double oz = (nz > 1) ? box[0].z + 0.5*sz : box[0].z;

  const char * order = _modal_little_endian() ? "LittleEndian" : "BigEndian";

  fprintf (fp,
    "<?xml version=\"1.0\"?>\n"
    "<VTKFile type=\"ImageData\" version=\"1.0\" byte_order=\"%s\" header_type=\"UInt64\">\n"
    "  <ImageData WholeExtent=\"0 %d 0 %d 0 %d\""
    " Origin=\"%.16g %.16g %.16g\" Spacing=\"%.16g %.16g %.16g\">\n"
    "    <Piece Extent=\"0 %d 0 %d 0 %d\">\n"
    "      <PointData>\n",
    order, nx - 1, ny - 1, nz - 1, ox, oy, oz, sx, sy, sz, nx - 1, ny - 1, nz - 1);

  uint64_t off = 0;
  char safe[128];
  for (int a = 0; a < n_arrays; a++, off += stride) {
    _modal_vti_safe_name (names[a], safe, sizeof (safe));
    fprintf (fp,
      "        <DataArray type=\"Float64\" Name=\"%s\" NumberOfComponents=\"1\""
      " format=\"appended\" offset=\"%llu\"/>\n",
      safe, (unsigned long long)off);
  }
  fprintf (fp, "      </PointData>\n    </Piece>\n  </ImageData>\n"
               "  <AppendedData encoding=\"raw\">\n_");

  double * dtmp = qmalloc (plane, double);
  for (int a = 0; a < n_arrays; a++) {
    const double * src = ptrs[a];
    fwrite (&nbytes, sizeof (uint64_t), 1, fp);
    size_t pos = 0;
    for (int iz = 0; iz < nz; iz++)
      for (int iy = 0; iy < ny; iy++)
        for (int ix = 0; ix < nx; ix++)
          dtmp[pos++] = src[((size_t)ix*(size_t)ny + (size_t)iy)*(size_t)nz + (size_t)iz];
    fwrite (dtmp, sizeof (double), plane, fp);
  }
  free (dtmp);

  fprintf (fp, "\n  </AppendedData>\n</VTKFile>\n");
  fclose (fp);
  rename (tmp, path);
  free (path);
  free (tmp);
}

#endif // MODAL_VTI_H
