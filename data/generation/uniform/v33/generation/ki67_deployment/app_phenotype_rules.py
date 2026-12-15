"""Generate the phenotype definitions displayed by the v33 app."""
import hashlib
import json
from pathlib import Path

import pandas as pd
import roots


def write_rules(project, stage, labels, schema):
    rules_path=roots.checkout_path(
        project/'tmp/pubapp-endocrine-core-eligibility',
        'data/generation/uniform/app_v27_phenotype_rules.csv',
        'scripts/uniform/app_v27_phenotype_rules.csv',
    )
    rules=pd.read_csv(rules_path,keep_default_na=False)
    # Describe uncertainty at the point of use with the same denominator policy as the compiled data.
    explicit={'Unresolved identity':'Insufficient or competing evidence for a single final phenotype. The segmented cell contributes to eligible physical denominators.',
              'Panel undetected':'No qualifying cell-typing marker. The segmented cell contributes to eligible physical denominators.',
              'Endothelium Lymphatic':'Lymphatic endothelium assigned from reviewed physical PDPN staining and the confirmed lymphatic object, including marker competition and approved review rules.'}
    exocrine_context = ("For confirmed residual exocrine epithelium, compare whole-cell REDSEA CK19 with "
                        "the section-specific positivity threshold after reviewing any competing lineage evidence.")
    missing = "Missing CK19 is recorded separately."
    explicit["Ductal cell"] = f"{exocrine_context} A measured value above the threshold gives Ductal. {missing}"
    explicit["Acinar cell"] = f"{exocrine_context} A measured value at or below the threshold gives Acinar. {missing}"
    explicit['Fibroblast']='Fibroblast assignment requires intrinsic VIM or CD34 evidence supported by the cell outline, tissue context and reviewed lineage competition. SMA or PDPN positivity requires independent qualifying lineage evidence.'
    explicit['Stromal']='Stromal assignment requires qualifying cell-localized VIM or CD34 under the current rules, together with the reviewed morphology and tissue context. SMA or PDPN positivity requires independent qualifying lineage evidence.'
    direct={'Beta cell':'insulin','Alpha cell':'glucagon','Delta cell':'somatostatin','CHGA+ hormone-negative':'chromogranin A with no positive measured islet hormone'}
    for label,marker in direct.items():
        explicit[label]='A cell within a retained endocrine object with qualifying '+marker+' evidence. The same cell loses its endocrine assignment when CD45 and a second qualifying immune marker each exceed the brightest of insulin, glucagon, somatostatin and chromogranin A. The second marker must be CD3ε, CD4, CD8α, CD20, CD68 or CD163 and meet its positivity and lineage criteria.'
    for label in sorted(set(schema['broad_only_to_native']) - set(schema['terminal_to_native'])):
        explicit[label]='Cell-localized evidence supports the recorded broad lineage. The evidence for a specific subtype is undetermined.'
    for label in sorted(set(schema['broad_only_to_native']) & set(schema['terminal_to_native'])):
        note=explicit.get(label,rules.loc[rules.label.eq(label),'note'].iloc[0])
        explicit[label]=note+' The subtype status distinguishes named calls from cells supported only at the broad level.'
    for label,note in explicit.items():
        if label in rules.label.to_list():
            rules.loc[rules.label.eq(label),'note']=note
        elif label in labels:
            rules.loc[len(rules)]=['all',label,'','','',note]
    rules=rules[rules.label.isin(labels)]
    assert set(labels)==set(rules.label),(set(labels)-set(rules.label))
    target = stage / 'protein_phenotype_rules.csv'
    partial = target.with_suffix('.partial.csv')
    rules.to_csv(partial, index=False)
    partial.replace(target)


if __name__ == "__main__":
    deployment = roots.KI67 / "deployment"
    stage = deployment / "analysis-source"
    manifest = json.loads((stage / "uniform_release.json").read_text())
    app_src = deployment.parent / "release/app-src"
    vocabulary = roots.checkout_path(
        app_src,
        "pubapp/config/v33_cell_labels.json",
        "app/shiny_app/config/v33_cell_labels.json",
    )
    assert hashlib.sha256(vocabulary.read_bytes()).hexdigest() == manifest["public_label_schema_sha256"]
    write_rules(deployment.parents[2], stage, manifest["labels"], json.loads(vocabulary.read_text()))
