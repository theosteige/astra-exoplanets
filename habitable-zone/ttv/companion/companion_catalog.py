from meta import *
urls=[
  ('viztbl8.tsv',*viz('J/AJ/153/71/table8',8000)),
  ('ftp8.dat','https://vizier.cfa.harvard.edu/ftp/J/AJ/153/71/table8.dat'),
  ('ftp8.dat.gz','https://vizier.cfa.harvard.edu/ftp/J/AJ/153/71/table8.dat.gz'),
  ('cds8.dat','https://cdsarc.cds.unistra.fr/ftp/J/AJ/153/71/table8.dat'),
  ('aascds','https://content.cld.iop.org/journals/1538-3881/153/2/71/revision1/ajaa4b4et8_mrt.txt'),
  ('iop_listing.html','https://iopscience.iop.org/article/10.3847/1538-3881/153/2/71'),
  ('harvardftp','https://vizier.cfa.harvard.edu/viz-bin/ftp-index?J/AJ/153/71'),
  ('readme.html','https://vizier.cfa.harvard.edu/viz-bin/ReadMe/J/AJ/153/71?format=html&tex=true'),
]
for z in urls:fetch(*z)
