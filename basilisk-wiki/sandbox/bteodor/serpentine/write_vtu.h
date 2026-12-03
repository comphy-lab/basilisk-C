/* VTU output, one file per MPI rank (each rank writes only its own leaves). Each wet leaf gets its own four vertices, allowing
   adjacent quadtree leaves to have different sizes. Cut cells carry cs. */
static void write_vtu (const char *directory, int index, double time)
{
  char path[4096];
  int len = npe() > 1 ?
    snprintf(path, sizeof path, "%s/flow_%04d_p%03d.vtu", directory, index, pid()) :
    snprintf(path, sizeof path, "%s/flow_%04d.vtu", directory, index);
  if (len < 0 || len >= sizeof path) {
    fprintf (stderr, "VTU output path is too long\n");
    exit (EXIT_FAILURE);
  }
  FILE *fp = fopen(path, "w");
  if (!fp) {
    perror(path);
    exit (EXIT_FAILURE);
  }

  int count = 0;
  foreach (serial)
    if (cs[] > 0.)
      count++;

  fputs("<?xml version=\"1.0\"?>\n<VTKFile type=\"UnstructuredGrid\" version=\"0.1\" byte_order=\"LittleEndian\">\n<UnstructuredGrid>\n", fp);
  fprintf(fp, "<FieldData><DataArray type=\"Float64\" Name=\"TimeValue\" NumberOfTuples=\"1\" format=\"ascii\">%.17g</DataArray></FieldData>\n",time);
  fprintf(fp, "<Piece NumberOfPoints=\"%d\" NumberOfCells=\"%d\">\n",4*count,count);
  fputs("<Points><DataArray type=\"Float64\" NumberOfComponents=\"3\" format=\"ascii\">\n",fp);
  foreach (serial)
    if (cs[] > 0.) {
      double half = Delta/2.;
      fprintf(fp,"%.12g %.12g 0 %.12g %.12g 0 %.12g %.12g 0 %.12g %.12g 0\n",
              x-half,y-half,x+half,y-half,x+half,y+half,x-half,y+half);
    }
  fputs("</DataArray></Points>\n<Cells>\n<DataArray type=\"Int32\" Name=\"connectivity\" format=\"ascii\">\n",fp);
  for (int j = 0; j < count; j++)
    fprintf(fp,"%d %d %d %d\n",4*j,4*j+1,4*j+2,4*j+3);
  fputs("</DataArray>\n<DataArray type=\"Int32\" Name=\"offsets\" format=\"ascii\">\n",fp);
  for (int j = 1; j <= count; j++)
    fprintf(fp,"%d\n",4*j);
  fputs("</DataArray>\n<DataArray type=\"UInt8\" Name=\"types\" format=\"ascii\">\n",fp);
  for (int j = 0; j < count; j++)
    fputs("9\n",fp); // VTK_QUAD
  fputs("</DataArray></Cells>\n<CellData Scalars=\"pressure\" Vectors=\"velocity\">\n",fp);
  fputs("<DataArray type=\"Float64\" Name=\"velocity\" NumberOfComponents=\"3\" format=\"ascii\">\n",fp);
  foreach (serial)
    if (cs[] > 0.)
      fprintf(fp,"%.12g %.12g 0\n",u.x[],u.y[]);
  fputs("</DataArray>\n",fp);

  const char *names[] = {"pressure","fluid_fraction","tau_xx","tau_xy","tau_yy"};
  scalar * fields = {p,cs,tau_p.x.x,tau_p.x.y,tau_p.y.y};
  int field = 0;
  for (scalar value in fields) {
    fprintf(fp,"<DataArray type=\"Float64\" Name=\"%s\" format=\"ascii\">\n",names[field++]);
    foreach (serial)
      if (cs[] > 0.)
        fprintf(fp,"%.12g\n",value[]);
    fputs("</DataArray>\n",fp);
  }

  fputs("</CellData></Piece></UnstructuredGrid></VTKFile>\n",fp);
  if (fclose(fp)) {
    perror(path);
    exit (EXIT_FAILURE);
  }
}
