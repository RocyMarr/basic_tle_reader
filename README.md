# TLE Reader

A set of functions for reading/parsing TLE's. Directly using functions from the [sgp4sdp4 library](https://github.com/KJ7LNW/sgp4sdp4)
ported to C by Neoklis Kyriazis from other sources.

These functions read in TLE data in the 3LE format, for example, each line should be of this form:
'''
ISS (ZARYA)
1 25544U 98067A   04236.56031392  .00020137  00000-0  16538-3 0  9993
2 25544  51.6335 344.7760 0007976 126.2523 325.9359 15.70406856328906
'''

Functionalities include the extraction of satellite vectors, closest TLE to a given target, and TLES that pass through a particuilar Local Time of Ascending Node (LTAN).

# Usage
The Makefile attached is for a barebones application of the functions, to use them just create a main.c file and make sure to have '''#include "tle_reader.h"''' at the top of the file, then run
'''
Make
./tle_search
'''
