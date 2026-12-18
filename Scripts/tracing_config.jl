# Contact tracing decisions, used by simulation.jl. Include after lib/tracing.jl and venues_config.jl
# (needs TracingSpec, NightClub, Shop). The pipeline is explained at the top of lib/tracing.jl, every field in
# TracingSpec there. Isolation itself (on/off, compliance) is in simulation.jl.

TRACING = TracingSpec(
    # --- 1. Starting cases (placeholder: symptomatic cases only) ---
    detect_prob        = 0.01,    # chance that a symptomatic case is found
    detect_delay       = 2.0,    # days from symptom onset to being found

    # --- 2. Pipeline timing and capacity: found -> X -> isolated + contact list -> Y -> test ---
    find_delay         = 1.0,    # X: days from being found to isolation and the contact list
    test_delay         = 1.0,    # Y: days from isolation to the test
    retest_interval    = 2.0,    # days between tests of a positive, until negative
    max_depth          = 3,      # steps from a detected case (people at max_depth are tested but not listed)
    trace_capacity     = 10000,  # isolations + contact lists per day; the rest wait, free (nothing = unlimited)
    test_capacity      = 10000,  # tests + retests per day; the rest wait, still isolated (nothing = unlimited)
    queue_order        = :depth,   # who goes first: :depth (detected, then by depth), :fifo (earliest), :recent (latest)
    max_wait           = 10,  # days a queued step may wait before it is given up and the person released (nothing = forever)

    # --- 3. Who is found: chance per meeting ---
    # leaf setting type => chance that a meeting there is found
    # (container levels inherit: Department/Workplace/WorkplaceSite use Office, SchoolYear/School/SchoolComplex use SchoolClass)
    settings = Dict(
        Household    => 1.0,
        SchoolClass  => 1.0,
        Office       => 1.0,
        Municipality => 0.0,
        NightClub    => 0.4,
        Shop         => 0.4,
    ),
    recall_half_life   = 7.0,    # recall fades: a meeting's finding chance halves every this many days (nothing = off)
    recall_exempt      = [Household],  # setting types that never fade
    # the log only has meetings where one side was infectious; draw the found contacts it cannot have at listing:
    # :off, :count (counted in the summary only, same outcomes as :off), :on
    extra_contacts     = :count,

    # --- 4. How far back contact lists look ---
    max_incubation     = 7,      # with a known symptom onset S: from S - max_incubation ...
    no_onset_lookback  = 10,     # ... without one: this many days back
    min_find_chance    = 0.01,   # automatic cutoff: meetings whose finding chance (incl. fading) is below this are
                                 # not looked at (per setting type; never-fading types only by max_lookback; nothing = off)
    max_lookback       = 28,     # hard cutoff: never further back (older meetings dropped from memory)

    # --- 5. Tests ---
    test_lag           = 0.0,    # days after infection before a test can be positive
    sensitivity        = 1.0,    # chance that an infected person tests positive
    specificity        = 1.0,    # chance that a non-infected person tests negative
    # IMPACTFUL: when someone's first test is negative, release the people found only through them:
    # :all, :asymptomatic (only if they had no symptoms by the test), :off
    cancel_on_finder_negative = :asymptomatic,

    # --- 6. Who infected whom (judging found pairs; labels) ---
    min_incubation     = 0,      # incubation window [S - max_incubation, S - min_incubation] (placeholders; the
                                 # GEMS_AP pathogen fits 1 and 6; max_incubation is in section 4)
    max_infection_days = 16,     # longest infection: positive on day T = infected in [T - this, T]
    presymptomatic     = 1,      # days before onset labelled "uncertain" (zone column only)

    # --- 7. Random draws ---
    seed               = 1234,   # tracing's own random draws; never touch the simulation (nothing = drawn)
)

# which traces get a plot (tracing_chain_<k>.png and tracing_tree_<k>.png)
PLOTS = (
    n             = 1,           # number of traces to plot
    cases         = Int[],       # plot exactly these detected cases instead, e.g. [523024, 225794]
    rank_by       = :positives,  # pick the largest by :positives or by :tested (people found)
    min_positives = 2,           # only traces with at least this many positives (detected case included)
    max_positives = 26,          # ... at most this many positives
    max_tested    = 30,          # ... and at most this many people found (bigger plots are unreadable)
    labels        = true,        # letters on the positives (key in tracing_labels_<k>.csv)
)
