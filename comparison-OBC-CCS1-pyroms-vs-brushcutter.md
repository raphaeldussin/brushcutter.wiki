We compare results from the interpolation of SODA 3.3.1 (date = 01/08/1980) onto the CCS1 domain using
the older pyroms scripts and brushcutter.

![](https://github.com/raphaeldussin/brushcutter/blob/master/examples/dev/compare_obc_pyroms%2Bbrushcutter.png)

    import numpy as np
    import netCDF4 as nc
    import matplotlib.pylab as plt
    import pyroms

    # ROMS
    dataroms = '/Volumes/P1/ROMS-Inputs/CCS1/boundary/SODA_3.3.1/CCS_bdry_SODA3.3.1_y1980.nc'

    grd = pyroms.grid.get_ROMS_grid('CCS1')
    zw = grd.vgrid.z_w[:].squeeze()
    dz = zw[1:,:,:] - zw[0:-1,:,:]

    fidroms = nc.Dataset(dataroms,'r')
    uwest = fidroms.variables['u_west'][:]
    vsouth = fidroms.variables['v_south'][:]
    vnorth = fidroms.variables['v_north'][:]
    fidroms.close()

    UWEST = uwest[0,:,:].squeeze() * grd.hgrid.dy[:,0] * dz[:,:,0]
    UBTWEST = UWEST.sum(axis=0) / 1e+6

    VSOUTH = vsouth[0,:,:].squeeze() * grd.hgrid.dx[0,:] * dz[:,0,:]
    VBTSOUTH = VSOUTH.sum(axis=0) / 1e+6

    VNORTH = vnorth[0,:,:].squeeze() * grd.hgrid.dx[-1,:] * dz[:,-1,:]
    VBTNORTH = VNORTH.sum(axis=0) / 1e+6

    # MOM6
    datamom6 = '/Volumes/P4/workdir/raphael/CCS1_MOM_bdry/obc_daily_5day_CCS1.nc'

    fidmom6 = nc.Dataset(datamom6,'r')
    uwest = fidmom6.variables['u_segment_003'][:]
    dzwest = fidmom6.variables['dz_u_segment_003'][:]
    vsouth = fidmom6.variables['v_segment_002'][:]
    dzsouth = fidmom6.variables['dz_v_segment_002'][:]
    vnorth = fidmom6.variables['v_segment_001'][:]
    dznorth = fidmom6.variables['dz_v_segment_001'][:]
    fidmom6.close()

    UWEST2 = uwest[0,:,1::2,:].squeeze() * dzwest[0,:,1::2,:].squeeze() * grd.hgrid.dy[1:-1,0]
    UBTWEST2 = UWEST2.sum(axis=0) / 1e+6

    VSOUTH2 = vsouth[0,:,:,1::2].squeeze() * dzsouth[0,:,:,1::2].squeeze() * grd.hgrid.dx[0,1:-1]
    VBTSOUTH2 = VSOUTH2.sum(axis=0) / 1e+6

    VNORTH2 = vnorth[0,:,:,1::2].squeeze() * dznorth[0,:,:,1::2].squeeze() * grd.hgrid.dx[-1,1:-1]
    VBTNORTH2 = VNORTH2.sum(axis=0) / 1e+6

    plt.figure(figsize=[16.,6.])
    plt.subplot(131)
    plt.plot(grd.hgrid.lat_rho[:,0],UBTWEST,label='ROMS',color='k')
    plt.plot(grd.hgrid.lat_rho[1:-1,0],UBTWEST2,label='MOM6',color='r')
    plt.legend(loc=3)
    plt.ylabel('Barotropic Transport (Sv)')
    plt.xlabel('latitude')
    plt.title('Western Boundary')

    plt.subplot(132)
    plt.plot(grd.hgrid.lon_rho[0,:],VBTSOUTH,label='ROMS',color='k')
    plt.plot(grd.hgrid.lon_rho[0,1:-1],VBTSOUTH2,label='MOM6',color='r')
    plt.xlabel('longitude')
    plt.title('Southern Boundary')

    plt.subplot(133)
    plt.plot(grd.hgrid.lon_rho[-1,:],VBTNORTH,label='ROMS',color='k')
    plt.plot(grd.hgrid.lon_rho[-1,1:-1],VBTNORTH2,label='MOM6',color='r')
    plt.xlabel('longitude')
    plt.title('Northern Boundary')

    plt.savefig('compare_obc_pyroms+brushcutter.png')
