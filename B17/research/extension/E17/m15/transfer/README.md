> Distribution note. Six document pages have been reduced to identifiers and bibliographic metadata. See REDISTRIBUTION.md for the two manifests. The raw-capture discussion below describes the source archive.

# PappExtra · additional Caco-2 publications held apart from ExternalPapp

This is a retrospective source extension inside the same database. It contains additional publications with no document overlap with the earlier 92-assay search frame. Earlier documents are excluded even when they did not reach the previous final roster. Similar assays, authors or laboratories may occur in multiple documents. These records are distinct from a prospective blind challenge or an independent database.

## Data provenance

- [EMBL-EBI ChEMBL](https://www.ebi.ac.uk/chembldb/) release 37, dated 1 May 2026, retrieved 15 December 2026. Activities, assays and bibliographic metadata are ChEMBL data under [CC BY-SA 3.0](https://creativecommons.org/licenses/by-sa/3.0/). The adapted data in this folder are shared under the same terms. Transformations include filtering, connectivity and scaffold normalisation, grouping, unit mapping and addition of integer group IDs. See metadata.csv for document DOIs as reported by ChEMBL.
- ChEMBL activity retrieval queries requested [the cell target](https://www.ebi.ac.uk/chembl/api/data/activity.json?target_chembl_id=CHEMBL614058&standard_type=Papp&limit=1000&offset=0) and [generic ADMET](https://www.ebi.ac.uk/chembl/api/data/activity.json?target_chembl_id=CHEMBL612558&standard_type=Papp&limit=1000&offset=0). These two IDs cover most of the original frame. The second query is broad. Only human Caco-2 records matching the stated direction and metadata survived. The frame is not exhaustive. No row in Biogen's public table directly represents the requested Caco-2 A-to-B endpoint.
- Earlier [CAPRICHO](https://doi.org/10.1021/acs.jcim.6c00802) assay list and historical exclusion ledger are carried by R13. All 89 distinct source document IDs among its 92 initial assays were removed, along with all eligible connectivity keys and Murcko scaffolds represented anywhere in those 2,541 records and the three R13 source tables. Historical keys were also excluded. This pipeline makes no scaffold claim for the older historical ledger which records hashes of connectivity only.
- Direction and condition checks use the literal descriptions in ChEMBL. No group crosses assays. Papp values are normalized to 10^-6 cm/s by multiplying reported nanometres per second by 0.1 and keeping the three accepted micrometre-equivalent labels unchanged. For evaluation use asinh of the normalized positive Papp. Concentration, duration, passage and pH can differ across studies. Archive measurements provide no independent repeats.

## Reproduction

The eligibility rules are in SCREEN.md. The fixed SHA-256 of that plan is embedded in roster.py. To check the frozen files offline run python -B verify.py. For optional full reconstruction use Python 3.12, RDKit 2026.09.3, the earlier R13 package beside E17, and the R13 source tables retrieved with its Validation/src/sources.py. If the archive is extracted under a different name, place a copy of the unpacked R13 package directory under the name R13 beside E17.

~~~sh
python -B fetch.py
python -B extra.py
python -B roster.py
python -B verify.py
~~~

The first two scripts request 3,878 and 12,389 Papp records respectively. The third fetches assay and document metadata for the 110 assay and document IDs meeting the initial screen. The shortlisted activity records are in outcomes.json, keyed by activity_id in the activities array. The complete B17 archive also includes the 30 cached API pages under capture/. The raw capture for 16,267 records can be reacquired while the same version is served. Its hash manifest checks all downloaded pages including the status response and metadata. Live API serialization or database release changes can prevent byte-exact verification. Do not treat changed source files as a reproduction of the pinned panel.

Outcomes are absent from final_roster.csv. Acquisition necessarily returns public score records but those were not summarized in developing this screen. The roster code tests measurement availability, equality and the requested positivity criterion. Separate score comparisons use the frozen roster only. metadata.csv includes the initial candidate groups prior to final filtering. An activity's group membership is determined by final_roster.csv.

## Manual direction review after freezing the inclusive roster

The keyword match was inclusive. After freezing the 121-group roster, manual review of all 110 assay descriptions found three retained groups with metadata concerns. They remain in final_roster.csv to preserve the actual screening rule. The strict subset for assessing conventional A-to-B Papp excludes these three groups by original ID and recomputes the measurement plan under its own budget.

- Group 26, assay CHEMBL3404760, [publication](https://doi.org/10.1016/j.bmc.2015.03.011). The description offers both transport directions as alternatives. No per-record property or annotation in the ChEMBL activity records resolves the direction. The four records must be treated as direction-ambiguous.
- Groups 75 and 76, assay CHEMBL5122781, [publication](https://doi.org/10.1016/j.bmc.2022.116729). The description states apical-to-basolateral transport but uses the term intrinsic permeability for seven entries typed Papp in both reported and standardized fields. These are not assured to be conventional apparent permeability measurements.
- No further direct conflict in direction or endpoint naming was identified in the other descriptions. The remaining assays vary in protocols. For example, one explicitly mentions an ABBA assay and specifies apical-to-basal transport, and one reports a 4 mM concentration. Their procedures should not be described as interchangeable.

The inclusive roster has 121 groups, 484 distinct molecules and 108 publications. The strict roster has 118 groups, 473 molecules and 106 publications. The respective budgets are 242 and 236. All 108 retained assay metadata records were annotated Homo sapiens and Caco-2 with BAO_0000219. Both raw and normalized endpoint, relation and unit fields agree in all 484 rows. No score comparisons informed this metadata audit.
