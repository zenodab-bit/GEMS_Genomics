# Contact tracing decisions, used by simulation.jl. Include after lib/tracing.jl and venues_config.jl
# (needs TracingSpec, NightClub, Shop). The pipeline is explained at the top of lib/tracing.jl.

# which traces get a plot (tracing_chain_<k>.png and tracing_tree_<k>.png)
PLOTS = (
    n             = 1,           # number of traces to plot
    cases         = Int[],       # plot exactly these detected cases instead, e.g. [523024, 225794]
    rank_by       = :positives,  # pick the largest by :positives or by :tested (people found)
    min_positives = 2,           # only traces with at least this many positives (detected case included)
    max_positives = 26,          # ... at most this many positives
    max_tested    = 200,         # ... and at most this many people found (bigger plots are unreadable)
    labels        = true,        # letters on the positives (key in tracing_labels_<k>.csv)
)

# tracing decisions; fields are explained in lib/tracing.jl (TracingSpec)
TRACING = TracingSpec(
    # leaf setting type => chance that a meeting there is found
    # (container levels inherit: Department/Workplace/WorkplaceSite use Office, SchoolYear/School/SchoolComplex use SchoolClass)
    settings = Dict(
        Household    => 1.0,
        SchoolClass  => 1.0,
        Office       => 1.0,
        Municipality => 0.0,
        NightClub    => 1.0,
        Shop         => 1.0,
    ),
    find_delay         = 1.0,    # X: days from being found to isolation and the contact list
    test_delay         = 1.0,    # Y: days from isolation to the test
    retest_interval    = 2.0,    # days between tests of a positive, until negative
    max_incubation     = 7,      # incubation window: days before symptom onset ...
    min_incubation     = 0,      # ... (placeholders; the GEMS_AP pathogen fits 1 and 6)
    presymptomatic     = 1,      # days before onset labelled "uncertain" (zone column only)
    no_onset_lookback  = 10,     # days listed back for someone without a known symptom onset
    max_infection_days = 16,     # longest infection: positive on day T = infected in [T - this, T]
    max_depth          = 3,      # steps from a detected case (people at max_depth are tested but not listed)
    detect_prob        = 1.0,    # placeholder start: chance that a symptomatic case is found
    detect_delay       = 2.0,    # placeholder start: days from symptom onset to being found
    test_lag           = 0.0,    # days after infection before a test can be positive
    sensitivity        = 1.0,    # chance that an infected person tests positive
    specificity        = 1.0,    # chance that a non-infected person tests negative
    # IMPACTFUL: when someone's first test is negative, release the people found only through them:
    # :all, :asymptomatic (only if they had no symptoms by the test), :off
    cancel_on_finder_negative = :asymptomatic,
    recall_half_life   = 7.0,    # recall fades: a meeting's finding chance halves every this many days (nothing = off)
    recall_exempt      = [Household],  # setting types that never fade
    max_lookback       = 28,     # hard cutoff: contact lists never go back further (older meetings dropped)
    seed               = 1,      # tracing's own random draws; never touch the simulation
)
