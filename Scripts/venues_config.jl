# User decisions: which venue types exist, how many, and who goes.
# A venue type = one @venue_type line (its setting type and log char) + one VenueSpec; set enabled = false to switch
# one off.
# Fields are explained in venues.jl (VenueSpec). Individual venues: CSV files in Scripts/inputs/venues/.

# venue types: name, log char in the infections table (h m s w g c x y d o p are taken), description
@venue_type NightClub 'n' "A night club. Members are tonight's guests; refilled every day."
@venue_type Shop      'k' "A shop. Members are today's customers; refilled every day."

#                    Mon  Tue  Wed  Thu  Fri  Sat  Sun
const CLUB_DAYS  = (0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 0.0)
const SHOP_DAYS  = (1.0, 1.0, 1.0, 1.0, 1.0, 1.2, 0.0)   # closed on Sunday

# probability of going on a fully open day, by age (placeholders, to be calibrated)
club_attendance(a) = a < 18 ? 0.0  :
                     a <= 25 ? 0.10 :
                     a <= 35 ? 0.04 :
                     a <= 50 ? 0.01 : 0.0
shop_attendance(a) = a < 14 ? 0.0 : 0.10

# multipliers by sex:  (female, male, diverse)   (placeholders)
const CLUB_SEX   = (0.9, 1.1, 1.0)
const SHOP_SEX   = (1.1, 0.9, 1.0)

VENUES = [
    VenueSpec(type        = NightClub,
              enabled = true,
              venues_file = "inputs/venues/nightclubs.csv",   # one row per club
              contacts    = 5.0,                       # default if a row has none
              attendance  = club_attendance,
              sex_weights = CLUB_SEX,
              day_weights = CLUB_DAYS),

    VenueSpec(type        = Shop,
              enabled = true,
              n           = 200,                       # identical shops for now
              contacts    = 2.0,
              attendance  = shop_attendance,
              sex_weights = SHOP_SEX,
              day_weights = SHOP_DAYS),
]
