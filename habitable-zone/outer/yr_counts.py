"""A second pass over publicly indexed RV releases. Only catalog structures and counts."""
from xm_reg import *
import xm_counts
YR=Path('yields')
CATALOGS=['J/A+A/710/A311','J/A+A/706/A98','J/ApJ/801/79','J/A+A/677/A182','J/A+A/626/A31','J/A+A/689/A32','J/A+A/671/A10',
          'J/A+A/663/A48','J/A+A/678/A90','J/A+A/666/A143','J/A+A/692/A238','J/A+A/575/A119','J/AJ/157/52','J/other/Sci/377.1211',
          'J/AJ/160/3','J/AJ/160/22','J/AJ/170/154','J/A+A/686/A249','J/AJ/166/260','J/A+A/692/A206','J/A+A/666/A155','J/A+A/705/A260']
if __name__=='__main__':
    YR.mkdir(exist_ok=True)
    if (YR/'time_lock.json').exists():raise ValueError('locked')
    xm_counts.XM=YR
    xm_counts.query('catalogs',CATALOGS)
