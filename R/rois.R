# Define lobes manually
lobe_map <- list(
  global = c("global"),
  frontal   = c("cdmdfr", "frpole", "lobfr", "mobfr", "paracn", "parsopc", "parsobis", 
                "parstgris", "precn", "rrmdfr", "sufr"),
  parietal  = c("ifpl", "pc", "postcn", "sm", "supl"),
  temporal  = c("bankssts", "ehinal", "fusiform", "iftm", "mdtm", "parahpal", 
                "sutm", "tmpole", "trvtm"),
  occipital = c("cuneus", "lingual", "locc", "pericc"),
  cingulate = c("cdacate", "ihcate", "ptcate", "rracate"),
  insula   = c("insula")
)

# Abbreviation -> Desikan-Killiany region name
dk_names <- c(
  bankssts = "bankssts",
  cdacate = "caudalanteriorcingulate",
  cdmdfr = "caudalmiddlefrontal",
  cuneus = "cuneus",
  ehinal = "entorhinal",
  frpole = "frontalpole",
  fusiform = "fusiform",
  ifpl = "inferiorparietal",
  iftm = "inferiortemporal",
  ihcate = "isthmuscingulate",
  insula = "insula",
  lingual = "lingual",
  lobfr = "lateralorbitofrontal",
  locc = "lateraloccipital",
  mdtm = "middletemporal",
  mobfr = "medialorbitofrontal",
  paracn = "paracentral",
  parahpal = "parahippocampal",
  parsobis = "parsorbitalis",
  parsopc = "parsopercularis",
  parstgris = "parstriangularis",
  pc = "precuneus",
  pericc = "pericalcarine",
  postcn = "postcentral",
  precn = "precentral",
  ptcate = "posteriorcingulate",
  rracate = "rostralanteriorcingulate",
  rrmdfr = "rostralmiddlefrontal",
  sm = "supramarginal",
  sufr = "superiorfrontal",
  supl = "superiorparietal",
  sutm = "superiortemporal",
  tmpole = "temporalpole",
  trvtm = "transversetemporal"
)
stopifnot(setequal(names(dk_names), setdiff(unlist(lobe_map), "global")))
