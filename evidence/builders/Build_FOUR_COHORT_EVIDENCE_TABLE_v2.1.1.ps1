Set-StrictMode -Version Latest
$ErrorActionPreference = 'Stop'

$Root = 'E:\TP53_ALDH1A1_AML_FourCohort_v2'
$Contract = Join-Path $Root 'TP53_ALDH1A1_AML_FourCohort_Release_v2.0_Contract.txt'
$ExpectedContractHash = 'D6FE0FB902E8FF47FC256EDB54B2990B90A06E8DE3FDB4116FDF5ABD0617E72B'

$OutTable = Join-Path $Root 'FOUR_COHORT_EVIDENCE_TABLE_v2.1.1.tsv'
$OutProv  = Join-Path $Root 'FOUR_COHORT_EVIDENCE_PROVENANCE_v2.1.1.tsv'
$OutQC    = Join-Path $Root 'FOUR_COHORT_EVIDENCE_QC_v2.1.1.tsv'
$OutSum   = Join-Path $Root 'SHA256SUMS_FOUR_COHORT_EVIDENCE_v2.1.1.txt'

foreach ($p in @($OutTable,$OutProv,$OutQC,$OutSum)) {
    if (Test-Path -LiteralPath $p) { throw "STOP: output already exists: $p" }
}
if (-not (Test-Path -LiteralPath $Contract -PathType Leaf)) { throw "STOP: governing contract missing: $Contract" }
$ContractHash=(Get-FileHash -LiteralPath $Contract -Algorithm SHA256).Hash
if ($ContractHash -ne $ExpectedContractHash) { throw 'STOP: governing contract SHA256 mismatch.' }

function Require-FileIdentity {
    param([string]$Path,[int64]$Bytes,[string]$SHA256,[string]$Label)
    if (-not (Test-Path -LiteralPath $Path -PathType Leaf)) { throw "STOP: $Label missing: $Path" }
    $i=Get-Item -LiteralPath $Path
    if ($i.Length -ne $Bytes) { throw "STOP: $Label byte-size mismatch." }
    $h=(Get-FileHash -LiteralPath $Path -Algorithm SHA256).Hash
    if ($h -ne $SHA256) { throw "STOP: $Label SHA256 mismatch." }
    return [pscustomobject]@{Label=$Label;Path=$i.FullName;Bytes=$i.Length;SHA256=$h}
}
function Require-Literal {
    param([string]$Text,[string]$Literal,[string]$Label)
    if (-not $Text.Contains($Literal)) { throw "STOP: $Label missing required literal: [$Literal]" }
}
function Load-VerifiedText {
    param([string]$Path,[int64]$Bytes,[string]$SHA256,[string]$Label)
    $id=Require-FileIdentity -Path $Path -Bytes $Bytes -SHA256 $SHA256 -Label $Label
    $text=[System.IO.File]::ReadAllText($Path)
    return [pscustomobject]@{Identity=$id;Text=$text}
}

$V1 = 'E:\TP53_ALDH1A1_Zenodo_Release_v1.0_FROM_ZENODO\TP53_ALDH1A1_Zenodo_Release_v1.0'
$OchiPath = Join-Path $V1 'OCHI\Full_Ochi_ARID1A_ALDH1A1_Validation_Interpretation_v1.0.txt'
$BeatPath = Join-Path $V1 'BEAT_AML\BeatAML_TP53_ALDH1A1_External_Validation_Result_Manifest_v1.0.txt'
$BeatContract = Join-Path $V1 'BEAT_AML\BeatAML_TP53_ALDH1A1_External_Validation_Contract_v1.0.txt'
$TcgaPath = Join-Path $V1 'TCGA_LAML\TCGA_LAML_TP53_ALDH1A1_External_Validation_Result_Manifest_v1.0.txt'
$TcgaContract = Join-Path $V1 'TCGA_LAML\TCGA_LAML_TP53_ALDH1A1_External_Validation_Contract_v1.0.txt'

$Ochi=Load-VerifiedText $OchiPath 7490 '677A6155947F87F281A734C770D20ECA103EAE474148CEE82AD7A386814A221A' 'Ochi result'
$Beat=Load-VerifiedText $BeatPath 7416 '9321CA9F1230390A9535AFEE94431397738D08CB83B6C01FE7BE42512C8F4FCD' 'Beat AML result'
$BeatC=Load-VerifiedText $BeatContract 7711 '9DEE9C9D9877D9DE3DA4EABCEB767B5AAD9D25E247EAE69018F419A2229DA7E8' 'Beat AML prospective contract'
$Tcga=Load-VerifiedText $TcgaPath 7235 '44AB6D0A6AE18509304AC2E7AEB34A9A578BE1A8AF033435049473AA356E4362' 'TCGA-LAML result'
$TcgaC=Load-VerifiedText $TcgaContract 10048 '6455B16197149D87D3AA3347A62344F5FA59097436D64AA8F15752BB4F78024A' 'TCGA-LAML prospective contract'

# Semantic anchors. Fail closed if any authoritative source ceases to say exactly what v2.1.0 records.
foreach ($x in @(
    @($Ochi.Text,'Full eligible Ochi AML RNA population:','Ochi n anchor'),
    @($Ochi.Text,'  n = 1366','Ochi n'), @($Ochi.Text,'  TP53_MUT = 162','Ochi TP53_MUT'), @($Ochi.Text,'  TP53_WT = 1204','Ochi TP53_WT'),
    @($Ochi.Text,'  expression ~ TP53_status + Cohort','Ochi primary model'), @($Ochi.Text,'  TP53_MUT minus TP53_WT','Ochi primary effect'),
    @($Ochi.Text,'  +2.15480668287226','Ochi ALDH1A1 primary estimate'), @($Ochi.Text,'  8.4059833837231e-32','Ochi ALDH1A1 one-sided p'),
    @($Ochi.Text,'  every estimate positive = TRUE','Ochi LOO direction'), @($Ochi.Text,'  every 95% CI excludes zero positively = TRUE','Ochi LOO inference'),
    @($Ochi.Text,'ALDH1A1-high is a strong, cross-cohort, specimen-robust TP53-associated','Ochi interpretation'),
    @($Beat.Text,'  n = 409','Beat n'), @($Beat.Text,'  TP53_MUT = 36','Beat TP53_MUT'), @($Beat.Text,'  TP53_WT = 373','Beat TP53_WT'),
    @($Beat.Text,'  ALDH1A1 total-gene normalized RNA expression','Beat endpoint'), @($Beat.Text,'  model = ALDH1A1 ~ TP53_status','Beat model'),
    @($Beat.Text,'  +2.08006728208067','Beat primary estimate'), @($Beat.Text,'  1.1046671098957e-7','Beat primary one-sided p'),
    @($Beat.Text,'  +0.444593386952636','Beat rank-biserial'), @($Beat.Text,'The prespecified Beat AML external validation hypothesis was supported.','Beat interpretation'),
    @($Beat.Text,'Every leave-one-out 95% CI excludes zero positively:','Beat LOO anchor'),
    @($Tcga.Text,'n = 170','TCGA n'), @($Tcga.Text,'TP53_MUT = 14','TCGA TP53_MUT'), @($Tcga.Text,'TP53_WT = 156','TCGA TP53_WT'),
    @($Tcga.Text,'  ALDH1A1 total-gene RSEM RNA expression','TCGA endpoint'), @($Tcga.Text,'  ALDH1A1 ~ TP53_status','TCGA model'),
    @($Tcga.Text,'  +1471.8937198718','TCGA primary estimate'), @($Tcga.Text,'  0.0179468547620438','TCGA primary one-sided p'),
    @($Tcga.Text,'  +0.663919413919414','TCGA rank-biserial'), @($Tcga.Text,'  POSITIVE DIRECTIONAL EXTERNAL VALIDATION WITH LIMITED','TCGA interpretation'),
    @($Tcga.Text,'Every 95% CI excludes zero positively:','TCGA LOO anchor')
)) { Require-Literal -Text $x[0] -Literal $x[1] -Label $x[2] }

# Leucegene: bind each claim to its exact sealed result artifact; retain executor as implementation provenance.
$LeuRoot='E:\Leucegene\TP53_ALDH1A1_Leucegene_Analysis_v1'
$LeuExec='E:\Leucegene\Analyze_Leucegene_TP53_ALDH1A1_v1.0.1.R'
$LeuPrimaryPath=Join-Path $LeuRoot 'Leucegene_ALDH1A1_PrimaryResult_v1.tsv'
$LeuHumanPath=Join-Path $LeuRoot 'Leucegene_ALDH1A1_Result_v1.txt'
$LeuRobustPath=Join-Path $LeuRoot 'Leucegene_ALDH1A1_RobustnessSummary_v1.tsv'
$LeuSealPath=Join-Path $LeuRoot 'SHA256SUMS_Leucegene_ALDH1A1_Analysis_v1.txt'

$LeuExecId=Require-FileIdentity $LeuExec 19921 'AF2B064610652E865623F7227198B70E59646EA69ADF5023941F322D225FA8AF' 'Leucegene executor'
$LeuPrimaryId=Require-FileIdentity $LeuPrimaryPath 600 '288C2B5B6BBC1AA3D846A702E7B877908C18250467F5FF9D787DBE23DE856973' 'Leucegene primary result'
$LeuHuman=Load-VerifiedText $LeuHumanPath 719 'F75F3828E9372A7380228740AF5CBEB7DDE713C45BA0EA84EF32F326FC0BD8F6' 'Leucegene human-readable result'
$LeuRobustId=Require-FileIdentity $LeuRobustPath 482 '360575A8725653A5F0822BF4C3F9BCC5F53B670AD5F7129E92EC167977A3BB25' 'Leucegene robustness summary'
$LeuSeal=Load-VerifiedText $LeuSealPath 850 '13D49DAB0151559783620C2C1FE596E23BBCAAE4BEB9F465545B1D3ECA4BAE00' 'Leucegene output seal'

foreach ($x in @(
    @($LeuSeal.Text,'288C2B5B6BBC1AA3D846A702E7B877908C18250467F5FF9D787DBE23DE856973  Leucegene_ALDH1A1_PrimaryResult_v1.tsv','Leucegene primary result seal membership'),
    @($LeuSeal.Text,'360575A8725653A5F0822BF4C3F9BCC5F53B670AD5F7129E92EC167977A3BB25  Leucegene_ALDH1A1_RobustnessSummary_v1.tsv','Leucegene robustness seal membership'),
    @($LeuSeal.Text,'F75F3828E9372A7380228740AF5CBEB7DDE713C45BA0EA84EF32F326FC0BD8F6  Leucegene_ALDH1A1_Result_v1.txt','Leucegene human-readable result seal membership'),
    @($LeuHuman.Text,'Interpretation: SUPPORTIVE','Leucegene interpretation'),
    @($LeuHuman.Text,'Comparison group called TP53_WT: NO','Leucegene no-WT-upgrade boundary'),
    @($LeuHuman.Text,'LOO positive-direction iterations: 55 / 55','Leucegene LOO direction'),
    @($LeuHuman.Text,'LOO one-sided p<0.05 iterations: 55 / 55','Leucegene LOO inference')
)) { Require-Literal -Text $x[0] -Literal $x[1] -Label $x[2] }

$LeuPrimaryRows=@(Import-Csv -LiteralPath $LeuPrimaryPath -Delimiter "`t")
if ($LeuPrimaryRows.Count -ne 1) { throw "STOP: Leucegene primary result expected one row; observed $($LeuPrimaryRows.Count)." }
$LeuPrimary=$LeuPrimaryRows[0]
$LeuRobustRows=@(Import-Csv -LiteralPath $LeuRobustPath -Delimiter "`t")
if ($LeuRobustRows.Count -ne 1) { throw "STOP: Leucegene robustness summary expected one row; observed $($LeuRobustRows.Count)." }
$LeuRobust=$LeuRobustRows[0]

$RequiredPrimaryFields=@{
    Candidate_ID='LEUCEGENE_GSE232129'; Endpoint='ALDH1A1'; Representation='RSEM unstranded TPM'; Transformation='log2(TPM + 1)';
    PositiveLabel='TP53_CURATED_MUTATION_PRESENT'; PositiveN='55'; ComparisonLabel='NO_CURATED_TP53_MUTATION_REPORTED_IN_PORTAL'; ComparisonN='397';
    DeltaMean='1.14025911585719'; RatioScale_2PowDeltaMean='2.20420608357589'; WelchOneSidedP='0.000191930387963958';
    WelchTwoSidedP='0.000383860775927916'; WelchTwoSidedCI95_Lower='0.532536596434745'; WelchTwoSidedCI95_Upper='1.74798163527963';
    PrespecifiedDirection='positive minus comparison > 0'; Interpretation='SUPPORTIVE'
}
foreach ($k in $RequiredPrimaryFields.Keys) {
    if ([string]$LeuPrimary.$k -cne [string]$RequiredPrimaryFields[$k]) { throw "STOP: Leucegene primary field mismatch: $k" }
}
$RequiredRobustFields=@{
    WilcoxonOneSidedP='5.77074856657178e-05'; LOOIterations='55'; LOOMinDeltaMean='1.04943935177707';
    LOOMaxDeltaMean='1.1968032038295'; LOOPositiveDirectionCount='55'; LOOWelchOneSidedPBelow0_05_Count='55'
}
foreach ($k in $RequiredRobustFields.Keys) {
    if ([string]$LeuRobust.$k -cne [string]$RequiredRobustFields[$k]) { throw "STOP: Leucegene robustness field mismatch: $k" }
}

$rows=@(
[pscustomobject][ordered]@{Cohort_ID='eCHROMA_Ochi';Resource='eCHROMA/Ochi';Role_in_evidence_chain='DISCOVERY_AND_WITHIN_RESOURCE_GENERALIZATION';AML_population='Full eligible Ochi AML RNA population';TP53_classification_positive='TP53_MUT';TP53_classification_comparison='TP53_WT';N_total='1366';N_positive='162';N_comparison='1204';Expression_source='Ochi RNA expression as frozen in source analysis';ALDH1A1_measure='Expression outcome in model expression ~ TP53_status + Cohort';Primary_effect_definition='Adjusted TP53_MUT minus TP53_WT coefficient';Effect_estimate='+2.15480668287226';Effect_scale='Source-specific Ochi RNA expression coefficient; not assumed cross-dataset interchangeable';Primary_P='8.4059833837231e-32 prespecified positive-direction';Robustness_result='1366 leave-one-specimen-out iterations; estimate range [+2.12217294030651,+2.19763742079969]; every estimate positive; every 95% CI excludes zero positively';Direction='HIGHER_IN_TP53_MUT';Prospective_status='DISCOVERY_THEN_PRESPECIFIED_FULL_POPULATION_GENERALIZATION';Interpretation='STRONG_FULL_OCHI_GENERALIZATION';Key_limitation='Association does not establish causation or ARID1A mediation; source-specific expression scale.';Source_artifact=(Split-Path -Leaf $OchiPath);Source_SHA256=$Ochi.Identity.SHA256},
[pscustomobject][ordered]@{Cohort_ID='Beat_AML';Resource='Beat AML';Role_in_evidence_chain='PROSPECTIVE_EXTERNAL_VALIDATION';AML_population='Frozen Beat AML baseline population';TP53_classification_positive='TP53_MUT';TP53_classification_comparison='TP53_WT';N_total='409';N_positive='36';N_comparison='373';Expression_source='Beat AML normalized-expression matrix';ALDH1A1_measure='ALDH1A1 total-gene normalized RNA expression';Primary_effect_definition='TP53_MUT minus TP53_WT coefficient from ALDH1A1 ~ TP53_status, HC3';Effect_estimate='+2.08006728208067';Effect_scale='Source-specific Beat AML normalized-expression coefficient; rank-biserial +0.444593386952636';Primary_P='1.1046671098957e-7 prespecified positive-direction one-sided';Robustness_result='Complete leave-one-patient-out directional and positive-CI persistence';Direction='HIGHER_IN_TP53_MUT';Prospective_status='PROSPECTIVE_VALIDATION';Interpretation='SUPPORTED';Key_limitation='Association does not establish causality; raw coefficients are not assumed directly comparable across datasets.';Source_artifact=(Split-Path -Leaf $BeatPath);Source_SHA256=$Beat.Identity.SHA256},
[pscustomobject][ordered]@{Cohort_ID='TCGA_LAML';Resource='TCGA-LAML';Role_in_evidence_chain='PROSPECTIVE_EXTERNAL_VALIDATION';AML_population='170 mutation-covered primary AML patients with RNA-seq V2 RSEM';TP53_classification_positive='TP53_MUT';TP53_classification_comparison='TP53_WT within mutation-covered population';N_total='170';N_positive='14';N_comparison='156';Expression_source='RNA-seq V2 RSEM expression';ALDH1A1_measure='ALDH1A1 total-gene RSEM RNA expression';Primary_effect_definition='TP53_MUT minus TP53_WT coefficient from ALDH1A1 ~ TP53_status, HC3';Effect_estimate='+1471.8937198718';Effect_scale='TCGA RSEM-scale expression coefficient; rank-biserial +0.663919413919414';Primary_P='0.0179468547620438 prespecified positive-direction one-sided';Robustness_result='Positive effect in all 170 leave-one-patient-out and all 14 leave-one-TP53-mutant-out analyses; complete LOO positive-CI persistence = NO';Direction='HIGHER_IN_TP53_MUT';Prospective_status='PROSPECTIVE_VALIDATION';Interpretation='POSITIVE_DIRECTIONAL_EXTERNAL_VALIDATION_WITH_LIMITED_LEAVE_ONE_OUT_CI_ROBUSTNESS';Key_limitation='Small TP53_MUT group; some leave-one-out CIs crossed zero; raw RSEM coefficients are not equated to other datasets.';Source_artifact=(Split-Path -Leaf $TcgaPath);Source_SHA256=$Tcga.Identity.SHA256},
[pscustomobject][ordered]@{Cohort_ID='Leucegene';Resource='Leucegene';Role_in_evidence_chain='PROSPECTIVELY_CONTRACTED_EXTERNAL_VALIDATION';AML_population='GSE232129 452-sample RNA cohort';TP53_classification_positive=$LeuPrimary.PositiveLabel;TP53_classification_comparison=$LeuPrimary.ComparisonLabel;N_total='452';N_positive=$LeuPrimary.PositiveN;N_comparison=$LeuPrimary.ComparisonN;Expression_source='GSE232129 RSEM unstranded TPM';ALDH1A1_measure=$LeuPrimary.Transformation;Primary_effect_definition='Mean positive minus mean comparison';Effect_estimate=$LeuPrimary.DeltaMean;Effect_scale=('log2(TPM+1); ratio-scale equivalent ' + $LeuPrimary.RatioScale_2PowDeltaMean);Primary_P=($LeuPrimary.WelchOneSidedP + ' one-sided Welch; ' + $LeuPrimary.WelchTwoSidedP + ' two-sided Welch; ' + $LeuRobust.WilcoxonOneSidedP + ' one-sided Wilcoxon');Robustness_result=($LeuRobust.LOOPositiveDirectionCount + '/' + $LeuRobust.LOOIterations + ' leave-one-positive-out effects positive; ' + $LeuRobust.LOOWelchOneSidedPBelow0_05_Count + '/' + $LeuRobust.LOOIterations + ' significant; delta range [' + $LeuRobust.LOOMinDeltaMean + ',' + $LeuRobust.LOOMaxDeltaMean + ']');Direction='HIGHER_IN_TP53_CURATED_MUTATION_PRESENT';Prospective_status='PROSPECTIVE_VALIDATION';Interpretation=$LeuPrimary.Interpretation;Key_limitation='Comparison group is not relabeled genomically proven TP53_WT; association does not establish causation.';Source_artifact=(Split-Path -Leaf $LeuPrimaryPath);Source_SHA256=$LeuPrimaryId.SHA256}
)

$prov=@(
    [pscustomobject]@{Cohort='eCHROMA/Ochi';ArtifactRole='AUTHORITATIVE_RESULT';Path=$OchiPath;Bytes=$Ochi.Identity.Bytes;SHA256=$Ochi.Identity.SHA256},
    [pscustomobject]@{Cohort='Beat AML';ArtifactRole='AUTHORITATIVE_RESULT';Path=$BeatPath;Bytes=$Beat.Identity.Bytes;SHA256=$Beat.Identity.SHA256},
    [pscustomobject]@{Cohort='Beat AML';ArtifactRole='PROSPECTIVE_CONTRACT';Path=$BeatContract;Bytes=$BeatC.Identity.Bytes;SHA256=$BeatC.Identity.SHA256},
    [pscustomobject]@{Cohort='TCGA-LAML';ArtifactRole='AUTHORITATIVE_RESULT';Path=$TcgaPath;Bytes=$Tcga.Identity.Bytes;SHA256=$Tcga.Identity.SHA256},
    [pscustomobject]@{Cohort='TCGA-LAML';ArtifactRole='PROSPECTIVE_CONTRACT';Path=$TcgaContract;Bytes=$TcgaC.Identity.Bytes;SHA256=$TcgaC.Identity.SHA256},
    [pscustomobject]@{Cohort='Leucegene';ArtifactRole='AUTHORITATIVE_PRIMARY_RESULT';Path=$LeuPrimaryPath;Bytes=$LeuPrimaryId.Bytes;SHA256=$LeuPrimaryId.SHA256},
    [pscustomobject]@{Cohort='Leucegene';ArtifactRole='HUMAN_READABLE_RESULT';Path=$LeuHumanPath;Bytes=$LeuHuman.Identity.Bytes;SHA256=$LeuHuman.Identity.SHA256},
    [pscustomobject]@{Cohort='Leucegene';ArtifactRole='ROBUSTNESS_SUMMARY';Path=$LeuRobustPath;Bytes=$LeuRobustId.Bytes;SHA256=$LeuRobustId.SHA256},
    [pscustomobject]@{Cohort='Leucegene';ArtifactRole='OUTPUT_INTEGRITY_SEAL';Path=$LeuSealPath;Bytes=$LeuSeal.Identity.Bytes;SHA256=$LeuSeal.Identity.SHA256},
    [pscustomobject]@{Cohort='Leucegene';ArtifactRole='IMPLEMENTATION';Path=$LeuExec;Bytes=$LeuExecId.Bytes;SHA256=$LeuExecId.SHA256}
)
$qc=@(
    [pscustomobject]@{Metric='GoverningContractSHA256';Value=$ContractHash},
    [pscustomobject]@{Metric='PreviousDOI';Value='10.5281/zenodo.25129090'},
    [pscustomobject]@{Metric='ReservedV2DOI';Value='10.5281/zenodo.25148922'},
    [pscustomobject]@{Metric='CohortsExpected';Value='4'},
    [pscustomobject]@{Metric='CohortsWithSourceEstablished';Value='4'},
    [pscustomobject]@{Metric='SemanticAnchorsVerified';Value='YES'},
    [pscustomobject]@{Metric='StatisticsReconstructed';Value='NO'},
    [pscustomobject]@{Metric='ExpressionMatricesOpened';Value='NO'},
    [pscustomobject]@{Metric='CrossDatasetRawEffectPooling';Value='NO'},
    [pscustomobject]@{Metric='NarrativeGenerated';Value='NO'}
)

$rows | Export-Csv -LiteralPath $OutTable -Delimiter "`t" -NoTypeInformation -Encoding UTF8
$prov | Export-Csv -LiteralPath $OutProv -Delimiter "`t" -NoTypeInformation -Encoding UTF8
$qc   | Export-Csv -LiteralPath $OutQC   -Delimiter "`t" -NoTypeInformation -Encoding UTF8

# Seal only after all three outputs exist.
$targets=@($OutTable,$OutProv,$OutQC)
$sumLines=@()
foreach ($p in $targets) {
    $h=(Get-FileHash -LiteralPath $p -Algorithm SHA256).Hash
    $sumLines += "$h  $(Split-Path -Leaf $p)"
}
[System.IO.File]::WriteAllLines($OutSum,$sumLines,[System.Text.Encoding]::ASCII)

# Independent post-write verification.
$bad=0
foreach ($line in Get-Content -LiteralPath $OutSum) {
    if ($line -notmatch '^([0-9A-F]{64})  (.+)$') { throw "STOP: malformed SHA256 manifest line: $line" }
    $expected=$matches[1]; $name=$matches[2]; $path=Join-Path $Root $name
    $actual=(Get-FileHash -LiteralPath $path -Algorithm SHA256).Hash
    if ($actual -ne $expected) { $bad++ }
}
if ($bad -ne 0) { throw "STOP: output hash mismatches = $bad" }

Write-Host "`n=== FOUR-COHORT EVIDENCE LEDGER v2.1.1 COMPLETE ===" -ForegroundColor Cyan
[pscustomobject]@{
    GoverningContractSHA256=$ContractHash
    Cohorts=4
    EvidenceRows=$rows.Count
    SemanticAnchorsVerified='YES'
    StatisticsReconstructed='NO'
    ExpressionMatricesOpened='NO'
    CrossDatasetRawEffectPooling='NO'
    OutputHashMismatches=$bad
    EvidenceTable=$OutTable
    ProvenanceTable=$OutProv
    QCTable=$OutQC
    Manifest=$OutSum
} | Format-List
Write-Host 'PASS: semantic four-cohort evidence ledger built and sealed from verified authoritative source statements.' -ForegroundColor Green
