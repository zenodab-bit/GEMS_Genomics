# Contact tracing decisions, shared by simulation.jl (live tracing) and trace_run.jl (tracing a saved run).
# Include after lib/tracing.jl and venue_types.jl (needs TracingSpec, NightClub, Shop).

# which traces get a plot (tracing_chain_<k>.png and tracing_tree_<k>.png)
PLOTS = (
    n             = 1,           # number of traces to plot
    cases         = Int[],       # plot exactly these detected cases instead, e.g. [523024, 225794]
    rank_by       = :positives,  # pick the largest by :positives or by :tested (people tested)
    min_positives = 2,           # only traces with at least this many positives (detected case included)
    max_positives = 26,          # ... at most this many positives
    max_tested    = 200,         # ... and at most this many people tested (bigger plots are unreadable)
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
    window         = 10,     # days looked back from the day a person is traced
    max_incubation = 7,      # meeting at most this many days before the infectee got sick
    min_incubation = 0,      # meeting at least this many days before the infectee got sick
    check_delay    = 0.5,    # days from tracing someone to testing their contacts (fractions add up)
    max_depth      = 3,      # steps from a found case (1 = test their contacts, trace no further)
    detect_prob    = 1.0,    # placeholder start: chance that a symptomatic case is found
    detect_delay   = 2.0,    # placeholder start: days from symptom onset to being found
    sensitivity    = 1.0,    # chance that an infected person tests positive
    specificity    = 1.0,    # chance that a non-infected person tests negative
    seed           = 1,      # tracing's own RNG; never touches the simulation
)
