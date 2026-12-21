Section 1: FSC_North
Section 2: FSC_NF (Nolso-Flugga)
Section 3: FSC_Center
Section 4: FSC_South (dogleg section)
Section 5: FSC_IFR (dogleg section)
Section 6: FSC_GridSWOT (Sections 6a to 6f are oriented along the IFR (looking northward), Sections 6v to 6z across (looking eastward)) 

Folder BathymetryPositions
%-------------------------%
The file Bathymetry_*.mat contains vectors reglon, reglat, regdist, regbat, which are lat/lon, distance from westernmost CTD station in km, and depth in m. Section 4 and 5 also contain the variable regdistsep, specifying the distance of the intersection point between the two fitted lines through the CTD stations for the dog legs.

Folder Hydrography
%-----------------%
The file FSC_*_07_2025_datagrid.mat contains the gridded variables X (distance grid in km, starting at the westernmost CTD station), Y (depth in m), THETA (Conservative Temperature), SAL (Absolute Salinity), and SIGMA (potential density). You can ignore the other variables.

Folder ABSGVEL
%--------------%
The file FSC_*_07_2025.mat contains the gridded variables  X (distance grid in km, starting at the westernmost CTD station, same as in hydrography file), Y (depth in m, same as in hydrography file), GVEL (relative geostrophic velocity in cm/s computed from the geopotential anomaly (dynamic height relative to surface) using GPAN = gsw_geo_strf_dyn_height(SAL,THETA,P,0); and GVEL_BTW = gsw_geostrophic_velocity(GPAN,LON,repmat(lat,size(Y,1),1));), and ABSGVEL (absolute geostrophic velocity, referenced to average velocity in mid-depth water column, cm/s). N is the velocity normal to the section from the LADCP data in cm/s (I usually disregard the uppermost and lowermost 50 m for referencing relative geostrophic velocities). You can ignore the other variables.



UPDATE 26.09.25
%---------------%
The bathymetry lines and gridded sections of hydrography and absolute geostrophic velocity were updated using the multi-beam bathymetry that Bob shared from the UFO 2025 cruise (Sections 1-4, FSC_North, FSC_NF, FSC_Center, FSC_South). Note that Section 3 (FSC_Center) is not exactly aligned with Bob's line, but located at an angle. The FAROX CTD stations projected onto this new bathymetry line have a maximum distance from the old line of 21km. 
Note that the names of the files containing the updated data are kept the same. The old files were moved into a sub-folder. 

 




