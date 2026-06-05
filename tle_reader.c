/*
    TLE_searcher: tle_reader.c    

    Author: Rocy Marr
    Uses files/functions from the sgp4sdp4 C port by Dr TS Kelso

    Functions for reading in and searching through TLE data
*/
#include <stdlib.h>
#define SGP4SDP4_CONSTANTS
#include "sgp4sdp4.h"
#include <stdio.h>
#include "tle_reader.h"

#define EARTH_RADIUS 6371000.0      // Earth's radius, m
#define EARTH_MASS 5.972e24       // Earth's mass, kg
#define G 6.67430e-11      // Gravitational constant, m^3 kg^-1 s^-2



#define TOL 1e-8
#define MAX_ITER 100

// defining array to store historic tle information
static tle_t *tle_array = NULL;
static int numTle = 0;

// Solve Kepler's Equation using Newton-Raphson
double solve_kepler(double M_rad, double e) {
    double E = M_rad;
    for (int i = 0; i < MAX_ITER; i++) {
        double fun = E - e * sin(E) - M_rad;
        double f_prime = 1 - e * cos(E);
        double delta = fun / f_prime;
        E -= delta;
        if (fabs(delta) < TOL)
            break;
    }
    return E;
}


// Cross product: c = a × b
void cross(double a[3], double b[3], double c[3]) {
    c[0] = a[1]*b[2] - a[2]*b[1];
    c[1] = a[2]*b[0] - a[0]*b[2];
    c[2] = a[0]*b[1] - a[1]*b[0];
}

// Magnitude of vector
double norm(double v[3]) {
    return sqrt(v[0]*v[0] + v[1]*v[1] + v[2]*v[2]);
}

// Compute RAAN from ECI position and velocity
double compute_raan(double r[3], double v[3]) {
    // Step 1: Angular momentum vector h = r × v
    double h[3];
    cross(r, v, h);

    // Step 2: Node vector n = k̂ × h
    double k[3] = {0, 0, 1};
    double n[3];
    cross(k, h, n);

    // Step 3: Compute RAAN from node vector (angle from x-axis)
    double n_mag = norm(n);
    if (n_mag < 1e-10) {
        return 0.0;  // Equatorial orbit (undefined RAAN)
    }

    double raan = acos(n[0] / n_mag);  // angle with x-axis

    if (n[1] < 0) {
        raan = 2 * M_PI - raan;  // adjust to full 0–2π range
    }

    return raan *  (1/de2ra); // in degrees 
}



// Convert eccentric anomaly to true anomaly
double eccentric_to_true_anomaly(double E, double e) {
    double tan_half_nu = sqrt((1 + e) / (1 - e)) * tan(E / 2.0);
    double nu = 2.0 * atan(tan_half_nu);
    nu = nu * (180.0 / M_PI);
    if (nu < 0)
        nu += 360.0;
    return nu;
}

/* Calculate_LatLonAlt from SGP4 in c, will calculate the geodetic
position of  an object given its ECI position pos and time. 
The calculations  assume the earth to be an oblate spheroid
as defined in WGS '84.*/

void Calculate_LatLonAlt_84(double time, vector_t *pos,  geodetic_t *geodetic)
{
  /* Reference:  The 1992 Astronomical Almanac, page K12. */

  double r,e2,phi,c;

  // modified to comply with WGS '84
  double f_84 = 3.352810665E-3;

  geodetic->theta = AcTan(pos->y,pos->x);/*radians*/
  geodetic->lon = FMod2p(geodetic->theta - ThetaG_JD(time));/*radians*/
  r = sqrt(Sqr(pos->x) + Sqr(pos->y));
  e2 = f_84*(2 - f_84);
  geodetic->lat = AcTan(pos->z,r);/*radians*/

  do
  {
	phi = geodetic->lat;
	c = 1/sqrt(1 - e2*Sqr(sin(phi)));
	geodetic->lat = AcTan(pos->z + xkmper*c*e2*sin(phi),r);
  }
  while(fabs(geodetic->lat - phi) >= 1E-10);

  geodetic->alt = r/cos(geodetic->lat) - xkmper*c;/*kilometers*/

  if( geodetic->lat > pio2 )
	geodetic->lat -= twopi;
}

// function to return geodetic altitude in kilometers
double get_geodetic_alt(double epoch, double y[]){

    vector_t pos = {0,0,0,0};

    pos.x = y[0]/1000.0;
    pos.y = y[1]/1000.0;
    pos.z = y[2]/1000.0;

    // contains lat, long, alt, and theta
    geodetic_t geodetic;

    // Compute the julian date from unix epoch
    double julian_date = (epoch / 86400.0) + 2440587.5;

    // get geodetic data
    Calculate_LatLonAlt_84(julian_date, &pos, &geodetic);
    
    return geodetic.alt;
}

// returns geodetic_alt struct, altitude in km, latitude and longitude in degrees.
geodetic_t geodetic_lat_long_alt(double x, double y, double z, double t) {
    vector_t pos = {0,0,0,0};

    pos.x = x/1000.0;
    pos.y = y/1000.0;
    pos.z = z/1000.0;
    
    // contains lat, long, alt, and theta
    geodetic_t geodetic;

    // Compute the julian date from unix epoch
    double julian_date = (t / 86400.0) + 2440587.5;

    // get geodetic data
    Calculate_LatLonAlt_84(julian_date, &pos, &geodetic);

    geodetic.lat *= 1/de2ra;
    geodetic.lon *= 1/de2ra;
    
    return geodetic;
}

// -----------------------------------------------------------------------------
// historic tle functions
// -----------------------------------------------------------------------------

// converts unix time to julian date
double unix2julian(double t){
    // Compute the julian date from unix epoch
    return (t / 86400.0) + 2440587.5;
}

// converts julian date into unix time
double julian2unix(double jd){
    struct tm cdate;
    Calendar_Date(jd, &cdate);
    Time_of_Day(jd, &cdate);
    cdate.tm_year -= 1900;
    cdate.tm_mon -= 1;
    return timegm(&cdate);
}

// converts unix time to norad epoch
double unix2norad(double t) {
    time_t unix_time = t;
    struct tm *utc = gmtime(&unix_time);

    int year = utc->tm_year + 1900;
    int yy = year % 100; // NORAD uses last two digits

    // Day of year (0-based, so add 1)
    int doy = utc->tm_yday + 1;

    // Fraction of the day
    double seconds_in_day = utc->tm_hour * 3600 + utc->tm_min * 60 + utc->tm_sec;
    double fraction_of_day = seconds_in_day / 86400.0;

    // Combine to YYDDD.FFFFF
    return yy * 1000 + doy + fraction_of_day;
}


// reads historic tle data
int read_historic_tle(char historic_filename[]){

    // open the file
    FILE *fp = fopen(historic_filename, "r");
    if (!fp) {
        perror("Error opening file");
        return 1;
    }

    char name[130], L1[130], L2[130];
    char buff[15];
    char tmp[12];
    int i;
    double last_epoch;

    while (fgets(name, sizeof(name), fp) &&
           fgets(L1, sizeof(L1), fp) &&
           fgets(L2, sizeof(L2), fp)) {

        numTle++;
        tle_array = (tle_t *)realloc(tle_array, numTle * sizeof(tle_t));
        
        // initializing tle struct
        tle_t tle = {0};

        // Sat name
        strncpy(tle.sat_name, name, sizeof(tle.sat_name));
        tle.sat_name[sizeof(tle.sat_name)-1] = 0;

        /* Terminate white space on the right side of the name */
        for (i = strlen(tle.sat_name)-1; i >= 0 && isspace((int)tle.sat_name[i]); i--)
            tle.sat_name[i] = 0;
        
        // Catalogue number
        char sat_num[6] = {0};
        strncpy(sat_num, &L1[2], 5);
        tle.catnr = atoi(sat_num);

        // Epoch
        char epoch_str[15] = {0};
        strncpy(epoch_str, &L1[18], 14);
        tle.epoch = atof(epoch_str);
        
        // International Designator (columns 9–16)
        strncpy(tle.idesg, &L1[9], 8);
        tle.idesg[8] = '\0';
        
        //First derivative of mean motion (columns 33–43)
        char xndt2o_str[11] = {0};
        strncpy(xndt2o_str, &L1[33], 10);
        tle.xndt2o = atof(xndt2o_str);

        // Second derivative (in exponential, columns 44–52)
        strncpy(buff, &L1[44], 1);
        buff[1] = '.';
        strncpy(&buff[2], &L1[45], 5);
        buff[7] = 'E';
        strncpy( &buff[8], &L2[50],2 );
        buff[10]='\0';
        tle.xndd6o = atof(buff);

        // BSTAR drag term (columns 53–61)
        strncpy( buff, &L1[53],1 );
        buff[1] = '.';
        strncpy( &buff[2], &L1[54],5 );
        buff[7] = 'E';
        strncpy( &buff[8], &L1[59],2 );
        buff[10]='\0';
        tle.bstar = atof(buff);

        /* Element Number */
        strncpy(buff, &L1[64],4);
        buff[4]='\0';
        tle.elset = atoi(buff);

        // Line 2 orbital elements

        // Inclination (columns 8–15)
        strncpy(tmp, &L2[8], 8); tmp[8] = 0;
        tle.xincl = atof(tmp);

        // RAAN (columns 17–24)
        strncpy(tmp, &L2[17], 8); tmp[8] = 0;
        tle.xnodeo = atof(tmp);

        // Eccentricity (columns 26–32)
        buff[0] = '.';
        strncpy(&buff[1], &L2[26], 7);
        buff[8] = '\0';
        tle.eo = atof(buff);

        // Argument of perigee (columns 34–41)
        strncpy(tmp, &L2[34], 8); tmp[8] = 0;
        tle.omegao = atof(tmp);

        // Mean anomaly (columns 43–50)
        strncpy(tmp, &L2[43], 8); tmp[8] = 0;
        tle.xmo = atof(tmp);

        // Mean motion (columns 52–62)
        strncpy(buff, &L2[52], 10); 
        buff[10] = '\0';
        tle.xno = atof(buff);

        // Revolution number (columns 63–68)
        strncpy(tmp, &L2[63], 5); tmp[5] = 0;
        tle.revnum = atoi(tmp);


        // append tle array
        tle_array[numTle - 1] = tle;

    } // end of tle reading
    fclose(fp);

    // Precompute: convert all TLE epochs to Unix seconds once at load
    for (int i = 0; i < numTle; i++) {
        double jd = Julian_Date_of_Epoch(tle_array[i].epoch);   // NORAD YYDDD → Julian
        tle_array[i].epoch_unix = julian2unix(jd);             // Julian → Unix seconds
    }
    return 0;
}

// Finds the TLE with the epoch closest to (but not after) the target epoch.
// Assumes tle_array is sorted by epoch in ascending order.
tle_t find_closest_tle(double target_epoch) {
    static int time_index_tle = 0;  // remember last position between calls

    // Move forward only if we're not at the last TLE
    // and the target time has passed the *next* TLE's epoch
    while (time_index_tle < numTle - 1 && target_epoch >= tle_array[time_index_tle + 1].epoch_unix) {
        time_index_tle++;
    }

    // If target_epoch is before the first TLE, clamp to first
    if (target_epoch < tle_array[0].epoch_unix) {
        time_index_tle = 0;
    }

    return tle_array[time_index_tle];
}

// gets relevant ECI coordinates
sgp4_tle_data_t sgp4_historic_data(double t_current){

    sgp4_tle_data_t sgp4dat = {0};

    double current_julian, current_norad, tle_jd, tle_time, tsince;

    current_julian = unix2julian(t_current);

    tle_t tle_data = find_closest_tle(t_current);

    // getting time since tle epoch in minuites
    tle_jd = Julian_Date_of_Epoch(tle_data.epoch);
    tle_time = tle_data.epoch_unix;
    tsince = (t_current - tle_time)/60.0;

    vector_t vel = {0,0,0,0};
    vector_t pos = {0,0,0,0};
    geodetic_t geodetic = {0,0,0,0};

    //computing coordinates
    ClearFlag(ALL_FLAGS);
    select_ephemeris(&tle_data);

    SGP4(tsince, &tle_data, &pos, &vel);

    // Scale position and velocity vectors to km and km/sec
    Convert_Sat_State(&pos, &vel);

    // Get the latitude, longitude, and altitude
    Calculate_LatLonAlt_84(current_julian, &pos, &geodetic);

    sgp4dat.time = t_current;
    sgp4dat.alt_km = geodetic.alt;
    sgp4dat.lon = geodetic.lon * (1/de2ra);
    sgp4dat.lat = geodetic.lat * (1/de2ra);
    sgp4dat.x = pos.x * 1000.0;
    sgp4dat.y = pos.y * 1000.0;
    sgp4dat.z = pos.z * 1000.0;
    sgp4dat.vx = vel.x * 1000.0;
    sgp4dat.vy = vel.y * 1000.0;
    sgp4dat.vz = vel.z * 1000.0;

    // if too long since last epoch end sgp4 data
    double sevendaysec = 86400 * 7;
    if (tsince > sevendaysec){
        sgp4dat.alt_km = 149.0;
        printf("week past last TLE\n");
    }
    if(geodetic.alt >= 1500.0){
        printf("Problematic TLE: %f, TLE julian date: %f, tsince: %f, tcurrent: %f\n",
               tle_data.epoch, tle_jd, tsince, t_current);
        sgp4dat.alt_km = 149.0;
    }
    return sgp4dat;
}

// finds the tle with the epoch for bootstrap
tle_t bootstrap_find_closest_tle(double target_epoch) {
    int time_index_tle = 0;
    // Move forward only if we're not at the last TLE
    // and the target time has passed the *next* TLE's epoch
    while (time_index_tle < numTle - 1 && target_epoch >= tle_array[time_index_tle + 1].epoch_unix) {
        time_index_tle++;
    }

    // If target_epoch is before the first TLE, clamp to first
    if (target_epoch < tle_array[0].epoch_unix) {
        time_index_tle = 0;
    }

    return tle_array[time_index_tle];
} 

// gets relevant ECI coordinates for bootstrap
sgp4_tle_data_t bootstrap_sgp4_historic_data(double t_current){

    sgp4_tle_data_t sgp4dat = {0};

    double current_julian, current_norad, tle_jd, tle_time, tsince;

    current_julian = unix2julian(t_current);

    tle_t tle_data = bootstrap_find_closest_tle(t_current);

    // getting time since tle epoch in minuites
    tle_jd = Julian_Date_of_Epoch(tle_data.epoch);
    tle_time = julian2unix(tle_jd);
    tsince = (t_current - tle_time)/60.0;

    vector_t vel = {0,0,0,0};
    vector_t pos = {0,0,0,0};
    geodetic_t geodetic = {0,0,0,0};

    //computing coordinates
    ClearFlag(ALL_FLAGS);
    select_ephemeris(&tle_data);

    SGP4(tsince, &tle_data, &pos, &vel);

    // Scale position and velocity vectors to km and km/sec
    Convert_Sat_State(&pos, &vel);

    // Get the latitude, longitude, and altitude
    Calculate_LatLonAlt_84(current_julian, &pos, &geodetic);

    sgp4dat.time = t_current;
    sgp4dat.alt_km = geodetic.alt;
    sgp4dat.lon = geodetic.lon * (1/de2ra);
    sgp4dat.lat = geodetic.lat * (1/de2ra);
    sgp4dat.x = pos.x * 1000.0;
    sgp4dat.y = pos.y * 1000.0;
    sgp4dat.z = pos.z * 1000.0;
    sgp4dat.vx = vel.x * 1000.0;
    sgp4dat.vy = vel.y * 1000.0;
    sgp4dat.vz = vel.z * 1000.0;

    return sgp4dat;
}

// Normalize angle
double normalize_deg(double deg) {
    deg = fmod(deg, 360.0);
    if (deg < 0) deg += 360.0;
    return deg;
}

// Compute right ascension of the sun
double compute_sun_ra(double jd) {
    // 1. Days since J2000.0 epoch
    double n = jd - 2451545.0;

    // 2. Mean Longitude (L) and Mean Anomaly (g)
    double L = normalize_deg(280.460 + 0.9856474 * n);
    double g = normalize_deg(357.528 + 0.9856003 * n);
    
    // Convert to radians for math functions
    double g_rad = g * (M_PI / 180.0);

    // 3. Ecliptic Longitude (lambda)
    double lambda = L + 1.915 * sin(g_rad) + 0.020 * sin(2 * g_rad);
    lambda = normalize_deg(lambda);
    double lambda_rad = lambda * (M_PI / 180.0);

    // 4. Obliquity of the Ecliptic (epsilon)
    double epsilon = (23.439 - 0.0000004 * n) * (M_PI / 180.0);

    // 5. Right Ascension (alpha)
    // atan2 handles the quadrant correction automatically
    double num = cos(epsilon) * sin(lambda_rad);
    double den = cos(lambda_rad);
    double ra_rad = atan2(num, den);

    return normalize_deg(ra_rad * (180.0 / M_PI));
}

void search_ltan(double target_ltan){
    // equivalent ltan (ascending 180 opposite to target)
    double target1 = target_ltan;
    double target2 = target1; //fmod(target_ltan + 180.0, 360.0);
    tle_t tle;

    double raan_deg;
    double ra_sun;
    double ltan_deg;
    double jd;
    struct tm date;

    //double tol = 1.0;  //+- 4 minuites of target
    double tol = 4.0;  //+- 16 minuites of target
    double diff1, diff2;
    double lastHit = -999.0;

    // Check all TLE's
    for(int i = 0; i < numTle; i++){
        tle = tle_array[i];

        jd = Julian_Date_of_Epoch(tle.epoch);
        ra_sun = compute_sun_ra(jd);
        raan_deg = tle.xnodeo;

        if (fabs(lastHit-raan_deg) < tol) continue;
        
        // Get ltan and normalize
        ltan_deg = (raan_deg - ra_sun) + 180.0;
        ltan_deg = fmod(ltan_deg, 360.0);
        if (ltan_deg < 0) ltan_deg += 360.0;

        diff1 = fmod(fabs(ltan_deg-target1), 360.0);
        diff1 = (diff1 > 180.0) ? (360.0 - diff1) : diff1;
        diff2 = fmod(fabs(ltan_deg-target2), 360.0); 
        diff2 = (diff2 > 180.0) ? (360.0 - diff2) : diff2;

        if (diff1 <= tol || diff2 <= tol){
            Calendar_Date(jd, &date);
            fprintf(stdout, "Hit Date:\n\t%d %d %d\n", 
                    date.tm_year, date.tm_mon, date.tm_mday);
            lastHit = raan_deg;
        }
    }
}

void freeTleData(void)
{
    free(tle_array);
    return;
}
