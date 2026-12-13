"""Use a smaller queue of single-transit seeds in the high-occupancy training scans."""
import search as s
import time,json,sys,os
from pathlib import Path
import pandas as pd,numpy as np
BASE=s.find
def quick(a,t0,dur,pl,ph,sgn):
    cap=26 if pl<10 else 36 if pl<20 else 54
    return BASE(a,t0,dur,pl,ph,sgn,cap=cap)
