"""Definitions for public Gaia DR4 *catalog* metadata only."""
from pathlib import Path
import hashlib,json,re,datetime,requests,csv,io
P=Path(__file__).resolve().parent
D=P/'gaia'
def utc():return datetime.datetime.now(datetime.timezone.utc).isoformat()
