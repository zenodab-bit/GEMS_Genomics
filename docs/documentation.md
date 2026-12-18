# GEMS Genomics documentation

As of 2026-12-18. Online version: https://claude.ai/artifact/Eqwy6EhWxqUYFpapqbXx5n

GEMS_Genomics runs GEMS (now the upcoming activity plans version) on a Düsseldorf-only population, adds venues whose attendees change every day (nightclubs, shops), and traces contacts during the run, with isolation, testing and limited capacities. This is a log in date order: when something changes, a new dated entry is added and older entries stay as they were.

## Open points

This list is kept up to date; everything below it is the dated log.

**Pinned (next up)**

1. Class-level action when a pupil tests positive: either close the class, or isolate all classmates by treating them as found by that pupil (same pipeline: isolated, tested, released if negative). Open: trigger (positive test or detection), whether these finds count toward the depth limit, and a separate label for them.

**Unsure, revisit**

1. With a tracing capacity, the test is timed from the actual isolation (isolation plus the test delay), so a waiting isolation also delays the test. The alternative is to keep the test timed from the find, so a long tracing queue could test people before they are isolated.
2. Steps that became pointless while waiting in a queue (the person was released, or their test was moved) are dropped without using capacity. In reality some of that work might still be done.

**Later**

1. A real way to find starting cases, including testing people without symptoms, instead of the current placeholder.
2. An option to wait before releasing people who tested negative (an infection caught very recently may not show yet).
3. Isolation that also stops household contacts.
4. A binary output format instead of CSV, if files get too big.
5. Several seeds per scenario; until then, isolation on and off can only be compared with a fixed seed.
6. Venues that open on specific dates instead of the same weekly pattern.
7. Extra report outputs: venue attendance per day, infections that follow from venue infections, number of people each case infects, top venues, attack rate by age.
8. Maybe: a run-info folder, and a comparison of runs with and without venues.
9. Decide what to do with the old GEMS 1.5 folder (GEMS_Genomics) after the January GEMS release.
10. A finding chance that falls with each generation of a chain (today only the hard depth limit).
11. People with symptoms in the tracing pipeline (discussed, kept as it is for now). Options: (a) treat detected cases as confirmed, without a first test; (b) time the test of people with symptoms from their symptoms (from onset, or a set number of days after symptoms end) instead of from isolation, and move it when symptoms start while waiting; (c) treat anyone with symptoms as a probable case: no test, contacts traced as for a positive, isolated until symptoms end plus a set number of days. Today everyone is tested the same way, and a detected case may test negative if it has already recovered. Caveat for (c): in the model symptoms always mean infection, so a diagnosis from symptoms would be too accurate unless symptoms from other illnesses are added.

**Known limitations**

1. Meetings between two non-infectious people are not logged, so tracing sees too few negative contacts and underestimates "multiple sources". The extra contacts option (2026-12-18) adds them when it is switched on.
2. Backward tracing (looking for who infected a case) is biased for the same reason: the contact log only holds meetings where one side was infectious. The extra contacts option addresses this too.
3. Possible data quirk: the share of Düsseldorf pupils at a school outside the city seems high.
4. Extra contacts are drawn as an approximation: slightly too many on days a person was not infectious (some drawn partners were infectious and already met them in the log), and settings and members are taken as they are on the day of the list.

## 2026-12-08: Starting point

**Decision:** build on the latest official GEMS release, 1.5.0, rather than the older 0.7.0 fork used in the hospital project. The project is a fork of GEMS, so later official releases can still be merged in.

## 2026-12-08: Düsseldorf population

The simulation uses only the people who live in Düsseldorf, cut out of the GEMS population for North Rhine-Westphalia (18.6 million people). The cut keeps 331,092 households and 613,918 people, plus the offices and school classes these people belong to. It is built once by a setup script and saved locally as population "DUS".

**Decision:** simulate Düsseldorf residents only, to keep runs small and fast. The price is that people who live elsewhere but work or study in the city are missing.

The cut has a commuter problem in both directions, because the rest of NRW is left out:

|  | Work (office) | School (class) |
| --- | --- | --- |
| Düsseldorf residents going outside the city | 89,881 of 270,667 residents with an office (33%) | 44,698 of 131,603 resident pupils (34%) |
| Non-residents coming into the city (missing from the simulation) | 216,853 of 397,639 people in Düsseldorf offices (55%) | 18,093 of 104,998 pupils in Düsseldorf classes (17%) |

Because of the missing non-residents, 11 of 15,597 Düsseldorf offices and 287 of 4,255 classes are left with no members and drop out entirely.

1. **Residents working or studying outside**: their offices and classes outside the city are kept, but contain only Düsseldorf residents. A switch in the script can drop these settings instead.
2. **In-commuters missing**: more than half the people working in Düsseldorf offices live elsewhere and are not simulated. Offices therefore stay but are thinned out, so contact and transmission at work are likely underestimated.
3. **Pupils**: 34% of resident pupils sit in a class outside the city, which seems high and may be a quirk of how the GEMS population was generated.

Counts were taken from the NRW data (version 3.2) on 2026-12-10. No location values were missing. With the default GEMS settings, Düsseldorf behaves like a stock GEMS city.

## 2026-12-08: First venue type, NightClub

The stock GEMS settings (households, school classes, offices) have fixed members. Nightclubs need the opposite: a different crowd every night, and closed on most days. So a new family of settings was added to the GEMS core, called temporary settings. Their members are emptied and refilled every day, and a venue only spreads infection on days when an infected person is inside.

**Decision:** model venues as temporary settings with members that change every day, rather than as fixed settings. This makes it possible to add more venue types the same way later.

NightClub was the first such type. Each day, people are drawn to go out based on their age, and each goer is placed in one of the clubs. A first Düsseldorf run showed infections happening in clubs.

All changes to the GEMS core are marked `# .zdb` so they can be found later.

## 2026-12-09: Venue machinery and a second type, Shop

The nightclub code was made general so that any number of venue types can be added in the same way. The work is split into two parts:

1. **Decisions** (one config file): which venue types exist, how many venues there are, how many contacts happen inside, and who goes when. The chance of going depends on age, sex and weekday.
2. **Machinery** (one code file): builds the venues, fills them every day after the infection step, and records who was in which venue on which day. It should rarely need changes.

Shop was added as the second type. Clubs are listed one by one in a table, each with its own size and popularity; shops are, for now, a set number of identical venues. For each type, the user sets who goes (by age and sex), on which weekdays and how often. All these values are placeholders for now.

A person decides separately for each venue type, so the same person can visit a club and a shop on the same day. When venues are full, the remaining goers stay home.

The run length and the random seed now come from the GEMS config file, and all venue draws use the simulation's own random generator, so a run with the same seed can be repeated exactly. Each run is saved to its own dated folder: the infection log, the venue visits and basic run info.

**Decision:** the concert (multi-event) model is not moved to this setup yet. The current paper stays on GEMS 1.1.2, and the redo with this venue approach comes after it.

## 2026-12-09: Contact tracing after the run

Contact tracing runs after the simulation, on a saved run. It asks who tracing would have reached, and isolates nobody, so the epidemic itself is never changed. Because it is separate, the same run can be traced again later with different settings. Tracing has its own random seed.

**Decisions:** tracing runs after the simulation, isolates nobody and needs no change to the GEMS core. Simulating and tracing are separate steps, so a saved run can be traced again days later.

How it works:

1. **Detection**: people with symptoms are detected with a set chance, a fixed number of days after their symptoms start. People without symptoms are never detected.
2. **Two directions**: for each detected case, tracing looks backward (who might have infected them) and forward (whom they met while infectious), within a set number of days.
3. **Contacts**: in households, school classes and offices, contacts are drawn the same way GEMS draws them during the simulation. In venues, either everyone who was there that day counts, or contacts are drawn the same way.
4. **Real transmissions**: any infection that actually happened between the case and someone else in that window is always included.
5. **Success**: each contact is traced with a chance that depends on the setting type.
6. **Chains**: optionally, traced contacts who turn out to be infected are traced in turn, up to a set depth.

**Decisions:** only detected cases start tracing; tracing looks both backward and forward; chains are possible up to a set depth; success chances are set per setting type; no time decay of contacts yet.

The result is a table with one row per contact found. Each row says where and when the two people met, in which direction, whether the contact was infected, whether this was a real transmission, and whether tracing reached them. Detection chance, delay, look-back, success chances and depth are all user parameters, currently set as placeholders.

## 2026-12-11: Moving to the GEMS activity plans version

The GEMS team is preparing a new version built around activity plans, planned for release in January 2027. It already does much of what this project had added by hand: a person can belong to several settings of the same type, new setting types can be defined outside the core, members can be added and removed while a run is going, and contact numbers can be scaled per setting.

**Decision:** move the project to this version. New settings such as venues can then be built on top of GEMS without changing the main GEMS code, which also makes future GEMS updates easier to take in.

The work continues in a new folder, GEMS_AP, a second copy of the same repository on its own test branch, with the same layout as before. It uses the version as tested at commit 4bedb6d, and the Düsseldorf population loads in it unchanged. The first step is to port the venues until everything that worked before, except tracing, works again. Tracing will be reworked afterwards. The previous folder, GEMS_Genomics, stays as it is for reference.

**Decision:** venues are still created by our own scripts from the venue table, after the population is built, and their properties (location, popularity, capacity, contacts) stay in our scripts rather than in the GEMS config file. The reasons:

1. GEMS only creates a setting that has members when the simulation is built, and renumbers it. Venues start empty and get different visitors every day, so they cannot come from the population or a membership file.
2. Giving every possible visitor a switched-off membership in every venue would mean millions of memberships even for the current venues, and GEMS allows at most 127 memberships per person.
3. GEMS has no place for custom venue properties such as popularity or capacity, and a config section may not apply to venues that do not exist yet when the simulation is built.
4. Keeping venues out of the population means changing a venue never needs a new population file.

The downside is that adding settings after the build is not a documented GEMS path, so the first test run of the ported venues has to confirm it works. If it does not, each venue can get one placeholder member at build time instead.

### Venues ported and tested

NightClub and Shop are now defined in our own scripts instead of the GEMS source, so GEMS itself is unmodified. Each venue keeps its own name, popularity, capacity and location. Visitors are added and removed every day through GEMS's own membership functions. A venue no longer needs to be switched on when an infected person enters, because the new GEMS spreads infection from each infectious person. Who goes where and when is unchanged.

## 2026-12-11: Contact log and day-by-day tracing

This replaces the tracing approach of 2026-12-09, which stays above for reference. Tracing no longer redraws contacts after the run. It reads a log of the contacts that actually happened, and it works one day at a time, using only what would be known on that day.

### Contact log

Every contact an infectious person makes during the run is saved: who met whom, on which day, in which setting, and whether it led to an infection.

**Decision:** log only the contacts of infectious people. GEMS only draws contacts for infectious people, so logging everyone's contacts is not possible. Tracing works without meetings between two non-infectious people, but they would make it more realistic (more people traced and testing negative, more links marked unknown because of multiple sources; see the known limitations below). Writing the log needs a small hook in the GEMS core: it records each contact at the moment GEMS draws it. The hook is marked `# .zdb` and stays off unless a script switches it on.

**Decision:** switch off GEMS's contact prethinning. With it on, GEMS draws only the share of contacts that could transmit, to save time, so the rest never exist and cannot be logged. With it off, the epidemic is the same in distribution but uses other random draws, and runs are slower.

**Decision:** save the log as a CSV file for now. If full-year runs make the file too big, switch to a binary format.

### How tracing works now

**Decision:** the tracer only sees undirected meetings: a day, two people and a setting. It does not see who was infectious or who infected whom, just as real contact tracers do not. The true infectors are used only at the end, to check how well tracing did.

**Decision:** tracing runs day by day and only uses what is known on that day. It runs after the sim, but it is written so that it can later run inside the simulation and support interventions such as isolation or quarantine.

1. **Finding cases**: tracing starts when a person is found. For now this is a placeholder: people with symptoms are found with a chance and after a delay, both user parameters. Better ways to find cases, including testing people without symptoms, come later.
2. **Look-back**: one look-back window per found person, with a user-set length, like a real interview. Separate backward and forward windows would need the direction of infection, which the tracer does not know.
3. **Finding contacts**: each meeting is found with a chance that depends on the setting type. Larger settings (department, school, ...) use the chance of their smallest level (office, school class).
4. **Testing**: people who are found are tested after a delay. Delays can be fractions of a day and add up along a chain; the day is rounded down.
    no specificity and sensitivity yet.
5. **Linking cases**: each person's "sick time" is their symptom onset if it has happened, otherwise their first positive test. Of two people who met, the one who got sick first is taken as the infector, if they met within a set window before the other person's sick time (shortest and longest incubation, both user parameters). Either person can come out as the infector.
6. **Unknown links**: a link is marked unknown when both got sick at the same time (direction unclear) or when a second, different possible source exists (multiple sources).
7. **Chains**: positive contacts are traced in turn, up to a user-set maximum depth.

### Known limitations

1. The log only contains meetings where one side was infectious, so tracing sees too few negative contacts, and "multiple sources" is underestimated.
2. Open: if the same two people meet in several setting levels on the same day, this counts as several meetings and gives extra chances to be found. These may be merged later.

## 2026-12-14: Tracing plots and test log

Tracing now writes a short text summary and a set of plots: outcomes by tracing depth, a day-by-day timeline, and chain diagrams that show who was found through whom.

**Decision:** one chain plot per detected case. It shows everyone that case's trace tested, down to the maximum depth, with negatives in grey. A person tested by two traces on the same day belongs fully to both.

Every test is now saved in its own table: when, who, who led to them, and the result. Each traced person also records which meeting led to them being found.

## 2026-12-17: Tracing moves inside the simulation

Tracing now runs live, day by day inside the simulation, instead of on a saved run afterwards. A first check gave identical results in both modes on the same run.

**Decision:** drop tracing after the run. With isolation, tracing changes the epidemic, so it can only run live. The separate tracing script is gone; tracing settings sit in one shared config file.

**Decision:** tests can now be imperfect, with a sensitivity and a specificity set by the user. Detected cases are tested too, so a false negative starts no trace. All tests check whether a person is infected at that moment.

Each run now gets its own results folder named by date, time and an animal name, so runs are easy to tell apart. Runs also save how long each phase took.

## 2026-12-17: Isolation

Tracing can now isolate people. Isolation uses GEMS's own quarantine (people stay home and only meet their household), and every step is a GEMS event, so it runs in the normal GEMS order of each day.

**Decision:** build isolation on GEMS's own intervention system (triggers, strategies and measures) instead of a separate scheduler. A case is detected through GEMS's symptom trigger, which starts a strategy whose measure makes the detection draw and starts tracing. Every later step (isolate, list contacts, test, release) is put on the GEMS event queue as a measure for its day. Our own tracer still decides who is found and how links are judged; only quarantine itself is set directly on the person.

How a person moves through it:

1. **Found**: a detected case, or a contact found by tracing.
2. **Isolated** after a delay, and their contacts are listed at that moment, which starts the same pipeline for them.
3. **Tested** after a further delay. Negative: released at once. Positive: stays isolated and is retested at a set interval until negative.

**Decisions:**

1. Delays are set in days, can be fractions, and are rounded to whole simulation days.
2. If a person is found again before their test, the test only moves if the new meeting is more recent than the one already known.
3. If a finder tests negative, the contacts found only through them are released too; this cascades.
4. Whether a person follows isolation is drawn once per person. People who do not comply are still listed, tested and traced.
5. Venues skip people in isolation when they fill up each day.
6. Every step (found, isolated, listed, tested, released, cancelled) is saved in one step log, together with whether the person was really infected.

**Decision: who infected whom.** Each person gets a window in which they were probably infected: from their symptom onset (between the shortest and longest incubation before it) and/or from a positive test (up to the longest infection before it), using both when both exist. A link between two people who met is accepted in the direction where a meeting falls in the infectee's window and the infector's window starts earlier. If only one direction fits, it is decided; if neither fits, there is no link; if both fit, the person who got sick first is taken as the infector, marked as a guess. Each link records how it was decided. Links are judged once.

## 2026-12-18: Scripts cleanup and first isolation run

The scripts were reorganised: one entry script with switches for tracing, saving contacts and isolation; config files for venues and tracing; the machinery in a library folder. The report is written at the end of each run from memory instead of being read back from files, and the venue visit table is no longer saved.

**Decision:** the test table is no longer saved either. Nothing used it: the test counts in the tracing summary are computed during the run, and each traced person's tests are already in the traced table.

**Decision:** a venue type is now declared in one place, the venue config file: one line gives its name and its letter in the infection log, next to the settings for who goes and when. All venue types share the same set of fields (name, popularity, capacity, location), written once in the venue machinery instead of copied per type.

A first short run with isolation worked end to end: isolated people caused no infections outside their households.

**Decision:** people who test negative are not retested, and test sensitivity does not depend on the stage of the infection. The delay between isolation and test is meant to be chosen so that the test falls when the infection should be detectable, which makes retesting negatives unnecessary. A stage-dependent sensitivity is more detail than the current goals need.

**Decision:** the same two people meeting on one day at several levels of one place (for example office and department, or class and school) now count as one meeting, kept at the most specific level they share, so they get one chance to be found. These levels are one place seen at different detail, not separate places. Meetings in different kinds of places on the same day (household, school, work, each venue type) still count separately.

**Decision:** tests can only be positive a set number of days after infection (a user parameter, zero by default). Before that, an infected person tests as not infected. The "truly infected" columns in the outputs are unchanged.

**Decision:** whether a person follows isolation is now set at the start of the run instead of the first time they are asked. Every person gets a random number at setup, stored on the person, and complies if it is below the compliance chance (one chance shared by everyone). With the same seed the same people are the compliant ones in every run, so raising the chance only adds people, which keeps comparisons clean.

**Decision:** people forget older contacts. The chance to find a meeting now halves every set number of days (the recall half-life, a user parameter) of the meeting's age on the day the contact list is made. Household meetings never fade. A hard cutoff (also a user parameter) stops contact lists from reaching further back and lets older meetings be dropped from memory. Fading with chain generations is left to the existing depth limit for now.

**Decision:** every run records its seed. When the GEMS config sets no seed, GEMS draws one; that seed is now saved in the run info and the run summary, marked as drawn, so any run can be repeated by putting it in the config. The tracer's own seed works the same way: if left unset, one is drawn and shown in the tracing summary. Runs made before this change cannot be repeated.

**Decision:** the release of contacts when their finder tests negative now applies only if the finder had no symptoms by the time of the test. A finder with symptoms may test negative because the infection is already over or not yet detectable, so their contacts stay isolated until their own tests clear them. The same check applies at every step down the cascade. The old behaviour (always release) and switching it off remain as options.

**Decision:** the detected case is always shown in the inferred-tree plot, even without a positive test.

**Decision:** a contact who has symptoms themselves is not released by this rule either; they stay isolated until their own test.

## 2026-12-18: Extra contacts for tracing

GEMS only draws contacts for infectious people, so a contact list only holds meetings with people who were infectious at the time. Someone who was never infected seems to have met only infected people. A new option adds the contacts the log cannot have, drawn when the contact list is made.

For each day in the list's window and each place the person was that day (household, school levels, work levels and the venues they actually went to), contacts are drawn at the place's own contact rate: twice the rate on days the person was not infectious (they meet others and others meet them), the rate itself on infectious days (their own contacts are already in the log). Partners are picked at random among the place's members, or that day's guests for a venue. People isolated that day are left out, and on the person's own isolated days only household contacts are drawn.

**Decision:** only the contacts that would be found are drawn: the number drawn already includes the finding chance and recall fading. This gives the same result as drawing every meeting and then finding each one, without drawing the many that would not be found. As a consequence the drawn contacts belong to one list only and are not kept as meetings, so a drawn meeting between two people can appear in one person's list and not in the other's.

**Decision:** a drawn partner who already met the person in the log on that day, in the same kind of place, is dropped: that meeting already had its chance to be found. Places with a finding chance of zero (the municipality) get no draws.

**Decision:** the option has three settings: off; count only, where the extra contacts are drawn and reported in the tracing summary but the list uses the log only, so every outcome stays the same as off; and on, where they are added to the list. The extra draws use their own random stream, which is what keeps count only identical to off.

## 2026-12-18: Automatic lookback limit and tracing config layout

**Decision:** contact lists stop looking back on their own once a meeting would almost never be found. A new user parameter sets the smallest finding chance still worth looking at: a meeting whose chance (setting chance with recall fading) is below it is skipped, both in the log and in the extra contacts. Each setting type therefore has its own lookback, shorter for low finding chances and fast fading, and settings whose chance is below the threshold are never looked at. Settings that never fade (households) are limited only by the hard cutoff, which still applies on top of everything. The tracing summary now shows how far back lists look for each setting type. Switched off, everything behaves as before.

The tracing config file was reorganised into groups in the order of the pipeline: starting cases, pipeline timing, who is found, how far back lists look, tests, judging who infected whom, and random draws. The plot settings moved to the end. No values changed.

## 2026-12-18: Limited tracing and testing capacity

Tracing and testing can now have a limited capacity per day, both user parameters: how many people can be isolated and have their contact list made, and how many tests (retests included) can be done. Without limits, everything runs as before. Steps beyond the day's capacity wait in a queue for the next day. People waiting to be isolated stay free, which is the real cost of an overloaded tracing team. People waiting for a test stay isolated.

**Decision:** retests share the test capacity with first tests, and the capacities are fixed numbers set by the user.

**Decision:** who goes first when a queue is longer than the capacity is an option: detected cases first and then by distance from the detected case (the default), first come first served, or the most recently found first.

**Decision (unsure, revisit):** with a tracing capacity, the test is timed from the actual isolation instead of from the find, so a delay in isolation also delays the test. While someone waits to be isolated, being found again does not move their test, because no test is set yet.

**Decision (unsure, revisit):** steps that became pointless while waiting (the person was released, or their test was moved) are dropped without using capacity.

The step log records how long each step waited, the isolation table has daily counts of steps done and still waiting, and the tracing summary shows the mean and longest wait and how many were still waiting at the end.

**Decision:** a step that has waited in a queue longer than a set number of days (a user parameter, off by default) is given up: the person is released from the pipeline (and from isolation if they were waiting for a test). An isolation that would only add a contact list for someone already isolated is simply dropped. A first run with low capacities showed the tracing queue growing without end and people being isolated weeks after they were found; health offices did drop old cases when overloaded. The summary counts the steps given up.

