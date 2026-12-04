## t-tests and one way anova on imageJ data 
## made by Leenah Benfekih 202311289 
## 11/10/2026

# inputting necessary data to begin, this is total ommatidia across all genotypes
om_counts <- data.frame(
  w1118 = c(708, 677, 690, 677),
  gal4 = c(691, 659, 829, 636),
  lacz = c(752, 762, 762, 747), 
  mnb = c(671, 694, 663, 687),
  foxo = c(318, 327, 301, 309), 
  mnfo = c(469, 485, 441, 458)
)
om_countsM <- colMeans(om_counts, na.rm = TRUE) # mean of each genotype ommatidia count 
om_countsSD <- apply(om_counts, 2, sd, na.rm = TRUE) # sd of each genotype ommatidia count

# calculating one way anova for total ommatidia
om_av <- aov(as.vector(as.matrix(om_counts)) ~ factor(rep(1:6, each = 4)) 
             ) # as.matrix() treats my dataframe as a matrix, and as.vector()
                # treats this matrix as a singular vector of all numbers.
                # the factor() function is grouping the variables in the
                # vector by 4 observations 6 times (for each genotype and their 4 observations)
summary(om_av)
# p - value was less than 0.05, so doing tukey post-hoc for some more information

TukeyHSD(om_av) 
# in the terminal, this shows the genotypes as numbered from 1-6. 1 = wildtype and 
# 6 = mnb/foxo. 

# repeating above steps for average ommatidium area 
om7 <- data.frame( 
  w1118 = c(1452.614, 1477.103, 1531.645, 1740.354, 1718.649, 1745.363, 1543.333, 
            1552.238, 1556.134, 1467.641, 1451.501, 1467.641),
  gal4 = c(1448.706, 1331.47, 1436.424, 1241.589, 1099.23, 1227.074, 1344.086,
           1336.294, 953.382, 1342.96, 1421.434, 1273.391),
  lacz = c(1322.924, 1469.297, 1456.496, 1189.352, 1420.321, 1493.229, 1773.991,
           1870.056, 1900.654, 1990.723, 2052.822, 2089.224),
  mnb = c(2259.434, 2037.158, 2214.685, 2150.13, 1927.121, 2139.86, 2043.48,
          1960.382, 1945.208, 2053.148, 2120.866, 2004.881),
  foxo = c(1105.856, 1723.065, 1031.279, 1395.816, 1123.665, 1645.148, 1040.715, 
           1289.333, 1022.561, 1077.061, 1234.421, 1199.355), 
  mnfo = c(968.575, 829.001, 1059.571, 914.982, 1025.517, 1128.795, 1121.479,
           1128.781, 1082.31, 1070.215, 1091.575, 1122.473)
)

# grouping above into the 3 observations they were originally taken in + mean of those 3
om7mean <- aggregate(
  om7, 
  by = list(rep(1:4, each = 3)), 
  FUN = mean 
)[-1] 

omM <- om7mean / 7 # divide the mean of each group of 3 we created by 7 

omM_av <- aov(as.vector(as.matrix(omM)) ~ factor(rep(1:6, each = 4))
              )

summary(omM_av)
TukeyHSD(omM_av)

# inputting total eye area data now
eyes <- data.frame(
  w1118 = c(118524.419, 127118.219, 111383.234, 103895.314),
  gal4 = c(101213.821, 97533.308, 92424.670, 97846.094),
  lacz = c(120209.118, 118981.909, 120803.521, 122932.352),
  mnb = c(104705.805, 110528.919, 101646.266, 102324.709),
  foxo = c(50156.934, 52567.940, 53450.640, 50493.095),
  mnfo = c(76494.890, 78554.152, 76191.010, 69692.091)
)

eye_av <- aov(as.vector(as.matrix(eyes)) ~ factor(rep(1:6, each = 4)))

summary(eye_av)
TukeyHSD(eye_av)

# one more time repeating the above for avg total bristles
bristle <- data.frame(
  w1118 = c(559, 526, 544, 518),
  gal4 = c(525, 480, 495, 487),
  lacz = c(561, 595, 582, 567),
  mnb = c(522, 508, 493, 498),
  foxo = c(12, 27, 16, 12),
  mnfo = c(47, 42, 18, 34)
)

bristle_av <- aov(as.vector(as.matrix(bristle)) ~ factor(rep(1:6, each = 4))
                  )
summary(bristle_av)
TukeyHSD(bristle_av)

# additionally, the mean and sd were pulled from the relevant genotype column
# using the functions mean(dataframe_name$genotype) and sd(dataframe_name$genotype)
