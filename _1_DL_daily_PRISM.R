library(prism)
prism_set_dl_dir("C:\\Users\\a426f262\\Dropbox\\Tick_ENM_PRISM\\MaxTemp")
get_prism_dailys("tmax"
                 , minDate = "2014-01-01"
                 , maxDate = "2022-12-31"
                 , keepZip = F)
prism_set_dl_dir("C:\\Users\\a426f262\\Dropbox\\Tick_ENM_PRISM\\MinTemp")
get_prism_dailys("tmin"
                 , minDate = "2014-01-01"
                 , maxDate = "2022-12-31"
                 , keepZip = F)
prism_set_dl_dir("C:\\Users\\a426f262\\Dropbox\\Tick_ENM_PRISM\\MeanTemp")
get_prism_dailys("tmean"
                 , minDate = "2014-01-01"
                 , maxDate = "2022-12-31"
                 , keepZip = F)
prism_set_dl_dir("C:\\Users\\a426f262\\Dropbox\\Tick_ENM_PRISM\\Precip")
get_prism_dailys("ppt"
                 , minDate = "2014-01-01"
                 , maxDate = "2022-12-31"
                 , keepZip = F)
prism_set_dl_dir("C:\\Users\\a426f262\\Dropbox\\Tick_ENM_PRISM\\MDT")
get_prism_dailys("tdmean"
                 , minDate = "2014-01-01"
                 , maxDate = "2022-12-31"
                 , keepZip = F)
prism_set_dl_dir("C:\\Users\\a426f262\\Dropbox\\Tick_ENM_PRISM\\MinVPD")
get_prism_dailys("vpdmin"
                 , minDate = "2014-01-01"
                 , maxDate = "2022-12-31"
                 , keepZip = F)
prism_set_dl_dir("C:\\Users\\a426f262\\Dropbox\\Tick_ENM_PRISM\\MaxVPD")
get_prism_dailys("vpdmax"
                 , minDate = "2014-01-01"
                 , maxDate = "2022-12-31"
                 , keepZip = F)