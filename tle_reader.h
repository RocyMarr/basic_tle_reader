/*
    TLE_searcher: tle_reader.c    

    Author: Rocy Marr
    Uses files/functions from the sgp4sdp4 C port by Dr TS Kelso

    Functions for reading in and searching through TLE data
*/
#include "sgp4sdp4.h"

typedef struct sgp4_tle_data{
    double time;
    double alt_km;
    double lat;
    double lon;
    double x;
    double y;
    double z;
    double vx;
    double vy;
    double vz;
} sgp4_tle_data_t;

double eccentric_to_true_anomaly(double E, double e);
double solve_kepler(double M_rad, double e); 
double compute_raan(double r[3], double v[3]);
void Calculate_LatLonAlt_84(double time, vector_t *pos,  geodetic_t *geodetic);
double get_geodetic_alt(double epoch, double y[]);
geodetic_t geodetic_lat_long_alt(double x, double y, double z, double t);
double unix2julian(double t);
double julian2unix(double jd);
double unix2norad(double t);
tle_t find_closest_tle(double target_epoch);
int read_historic_tle(char historic_filename[]);
sgp4_tle_data_t sgp4_historic_data(double t_current);
tle_t bootstrap_find_closest_tle(double target_epoch);
sgp4_tle_data_t bootstrap_sgp4_historic_data(double t_current);
double normalize_deg(double deg);
double compute_sun_ra(double jd);
void search_ltan(double target_ltan);
void freeTleData(void);

