# Create 30×50 grid with inclined plane rotated away from coordinate directions:

BEGIN {
	pi = 3.14159
	h0 = 1.0
	x0 = 0.0
	y0 = 0.0
	dx = 5.0
	nod = -9999.0
	nr = 30
	nc = 50
	mx = sin(40.0/180.0*pi)/cos(40.0/180.0*pi)
	my = sin(pi/6.0)/cos(pi/6.0)
    
    dem = "rot_incl_plane_DEM.asc"
    h0f = "rot_incl_plane_h0.asc"

	printf("ncols        %2d\n",  nc) >  dem
	printf("nrows        %2d\n",  nr) >> dem
	printf("xllcorner    %.2f\n", x0) >> dem
	printf("yllcorner    %.2f\n", y0) >> dem
	printf("cellsize     %.2f\n", dx) >> dem
	print("NODATA_value", nod)        >> dem

	printf("ncols        %2d\n",  nc) >  h0f
	printf("nrows        %2d\n",  nr) >> h0f
	printf("xllcorner    %.2f\n", x0) >> h0f
	printf("yllcorner    %.2f\n", y0) >> h0f
	printf("cellsize     %.2f\n", dx) >> h0f
	print("NODATA_value", nod)        >> h0f

	for (i=0; i<nr; i++) {
		for (j=0; j<nc-1; j++) {
			printf("%6.2f  ", ((i+0.5)*my + (nc-j-0.5)*mx) * dx) >> dem
			if (i > 9 && i < 20 && j > 1 && j < 11)
			    printf("%4.2f  ", h0) >> h0f
			else
			    printf("%4.2f  ", 0)  >> h0f
        }
		printf("%6.2f\n", ((i+0.5)*my + 0.5*mx) * dx) >> dem
		printf("0.00\n") >> h0f
	}
}
