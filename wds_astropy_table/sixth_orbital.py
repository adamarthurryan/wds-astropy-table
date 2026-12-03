from .parser import parse_file
import numpy as np


sixth_orbital_columns = [
    (1,18,'s','j2000'),                     # 2000 Coordinates (cols 1-18)
    (20,29,'s','id'),                       # WDS Id
    (31,44,'s','discoverer'),               # Discover designation and components, or other catalog designation.
    # ADS/HD/HIP: a component letter sometimes follows the number in the separator
    # column (e.g. HD 10361J, HIP 2552B); it is not part of the I5/I6 field and is dropped.
    (46,50,'i','ads_id'),                   # ADS (Aitken Double Star catalog) number.
    (52,57,'i','hd_id'),                    # HD catalog number.
    (59,64, 'i','hip_id'),                  # Hipparcos catalog number.
    (67,71, 'f', 'pri_mag'),                # Magnitude of the primary (usually V)
    (72,72, 's', 'pri_mag_flag'),           # primaty magnitude flag :
                                                # > = fainter than quoted magnitude
                                                # < = brighter than quoted magnitude 
                                                # v = variable magnitude
                                                # k = magnitude is in K-band or other infrared band
                                                # ? = magnitude is uncertain
    (73,78, 'f', 'sec_mag'),                # Magnitude of the secondary (usually V). Doc: T74,F5.2;
                                                # col 73 (separator) included because a few rows are
                                                # shifted left by one (HDS2502AB: 10.47).
    (79,79, 's', 'sec_mag_flag'),           # primaty magnitude flag :
                                                # > = fainter than quoted magnitude
                                                # < = brighter than quoted magnitude 
                                                # v = variable magnitude
                                                # k = magnitude is in K-band or other infrared band
                                                # ? = magnitude is uncertain
    (81,92, 'f', 'period'),                # Period (P)
    (93,93, 's', 'period_units'),            #  code for period units:
                                                # m = minutes (not yet used!)
                                                # h = hours (not yet used!)
                                                # d = days
                                                # y = years
                                                # c = centuries (rarely used)
    (94, 105, 'f', 'period_error'),         # Published formal error in P (in same units as for P).
                                                # Doc: T94,F11.6 (94-104); col 105 included because
                                                # some over-precise values spill into it (MKT 11Aa,Ab).
    (106, 114, 'f', 'semi_major'),           # Semi-major axis (a)
    (115,115, 's', 'semi_major_units'),           # code for semi-major axis units:
                                                # a = arcseconds
                                                # m = milliarcseconds (mas)
                                                # M = arcminutes (used only for alp Cen + Proxima Cen)
                                                # u = microarcseconds (uas - not yet used)
    (116, 124, 'f', 'semi_major_error'),    # Error in a. Units are the same as for a.
    (126, 133, 'f', 'inclination'),         # Inclination (i), in degrees.
    (135, 142, 'f', 'inclination_error'),   # Error in i.
    (144, 151, 'f', 'node'),                # Node (Omega), in degrees. An identified ascending node 
                                                # is indicated by an asterisk following the value. If 
                                                # the ascending node is later determined to off by 
                                                # 180deg, it is flipped, and a "q" code added to 
                                                # indicate the change. 
    (152, 152, 's', 'node_flag'),           # Node flag: '*' = identified ascending node,
                                                # 'q' = node flipped by 180deg (blank otherwise)
    (154, 161, 'f', 'node_error'),          #  Error in Omega.
    (163, 174, 'f', 'time_periastron'),          # The time of periastron passage (T0) 
    (175, 175, 's', 'time_periastron_units'),    # Perisastron code for units:
                                                # c = centuries (fractional year / 100; used only for 
                                                #   alp Cen + Proxima Cen) 
                                                # d = truncated Julian date (JD-2,400,000 days)
                                                # m = modified Julian date  (MJD = JD-2,400,000.5 days)
                                                # y = fractional Besselian year
    (176, 186, 'f', 'time_periastron_error'),    # Error in T0. Units are the same as for T0.
    (188, 195, 'f', 'eccentricity'),        # Eccentricity (e).
    (197, 204, 'f', 'eccentricity_error'),  # Error in e.
    (206, 213, 'f', 'lon_periastron'),      # Longitude of periastron (omega), in degrees, reckoned 
                                            # from the node as listed. If the published omega value 
                                            # is later determined to fall in the wrong quadrant, the 
                                            # value is flipped by 180deg; a letter "q" indicates the 
                                            # quadrant has been corrected.
    (214, 214, 's', 'lon_periastron_flag'), # omega flag: 'q' = quadrant corrected (blank otherwise)
    (215, 222, 'f', 'lon_periastron_error'),# Error in omega.
    (224, 227, 'i', 'equinox'),             # Equinox, if any, to which the node refers.

    (229, 232, 'i', 'last_date'),           # Date of the last observation used in the orbit 
                                            # calculation, if published.
    (234, 234, 'i', 'grade'),               # Orbit grade, ranging from 1 ("definitive") to 5 
                                                #  ("indeterminate"). Additionally, a grade of 8 is used
                                                #  for interferometric orbits based on visibilities 
                                                #  rather than rho and theta measures (hence not gradable
                                                #  by the present scheme) and a grade of 9 indicates an
                                                #  astrometric binary (also lacking rho and theta data).

    (236, 236, 's', 'notes'),               # A flag "n" to any notes for this system. 
    (238, 245, 's', 'reference'),           # A code for the reference (usually based on the name of 
                                                # the first author and the date of publication).

    (247, 264, 's', 'orbit_image'),          # Name of image file (png format) illustrating orbit and
                                                # all associated measures in the Washington Double Star 
                                                # database.
]
sixth_orbital_header_lines = 7

def parse_sixth_orbital(filename):
    table = parse_file(filename, sixth_orbital_columns, sixth_orbital_header_lines)
    table['discoverer_normalized'] = discoverer_orbital = np.strings.replace(table['discoverer'], ' ', '')
    return table
