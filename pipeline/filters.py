import glob
import os

import pandas as pd

import utils


def tissue_cutoff(host, default):
    '''Return a host-specific TISSUES cutoff, or the pipeline default when absent.'''
    cutoff = host.get('tissue_cutoff', default)
    if not isinstance(cutoff, (int, float)):
        raise TypeError(f"tissue_cutoff for {host.get('label', 'host')} must be numeric")
    return float(cutoff)


def apply_tissue_filter(config_file, valid_proteins, cutoff):
    hosts = utils.read_config(filepath=config_file, field='hosts')
    tissue_mapping = utils.read_config(filepath=config_file, field='tissues')
    tissues = {}
    for taxid in hosts:
        proteins = valid_proteins[taxid]
        if 'tissues_url' in hosts[taxid]:
            url = hosts[taxid]['tissues_url']
            filename = utils.download_file(url=url, data_dir='data/downloads')
            host_tissues, proteins = get_tissues(
                config_file, filename, proteins, tissue_cutoff(hosts[taxid], cutoff),
                tissue_mapping, taxid)
            tissues.update(host_tissues)

        valid_proteins[taxid] = proteins

    return tissues


def _filter_by_annotation(annotation_file, valid_proteins, cutoff, taxid, valid_values, score_col, transform):
    '''
    Scan a jensenlab TSV and keep proteins whose annotation (column 2) is in
    valid_values with a confidence score (score_col) of at least cutoff.
    '''
    annotations = {}
    kept = {}
    with open(annotation_file, 'r') as f:
        next(f, None)  # skip header
        for line in f:
            data = line.rstrip().split('\t')
            protein = f"{taxid}." + data[0]
            value = data[2]
            score = float(data[score_col])
            if protein in valid_proteins and score >= cutoff and value in valid_values:
                values = annotations.setdefault(protein, [])
                transformed = transform(value)
                if transformed not in values:
                    values.append(transformed)
                kept[protein] = valid_proteins[protein]

    return annotations, kept


def get_tissues(config_file, tissues_file, valid_proteins, cutoff, mapping, taxid):
    '''
    Get protein tissue expression for tissues relevant in the lifecycle of the studied
    parasites.
    '''
    parasites = utils.read_config(filepath=config_file, field='parasites')
    valid_tissues = set()
    for parasite in parasites.values():
        valid_tissues.update(parasite['tissues'])

    return _filter_by_annotation(tissues_file, valid_proteins, cutoff, taxid,
                                 valid_tissues, score_col=6, transform=lambda t: mapping[t])


def parasite_tissue_proteins(config_file, tissues, valid_proteins):
    '''
    {parasite taxid: host proteins expressed in a tissue it infects}. Hosts without
    tissue data pass unfiltered.
    '''
    hosts = utils.read_config(filepath=config_file, field='hosts')
    parasites = utils.read_config(filepath=config_file, field='parasites')
    mapping = utils.read_config(filepath=config_file, field='tissues')
    unfiltered = set()
    for taxid, host in hosts.items():
        if 'tissues_url' not in host:
            unfiltered.update(valid_proteins[taxid])

    infected = {}
    for taxid, parasite in parasites.items():
        labels = {mapping[t] for t in parasite['tissues']}
        infected[int(taxid)] = unfiltered | {protein for protein, expressed in tissues.items()
                                             if labels.intersection(expressed)}

    return infected


def parasite_targets(config_file, valid_proteins, reachable, infected, default_lifestyle):
    '''
    {parasite taxid: host proteins it can be predicted to bind}: those of the hosts it
    infects that its lifestyle reaches and that are expressed in a tissue it infects.
    '''
    hosts = utils.read_config(filepath=config_file, field='hosts')
    parasites = utils.read_config(filepath=config_file, field='parasites')
    lifestyles = get_parasite_lifestyles(config_file, set(reachable), default_lifestyle)
    targets = {}
    for taxid, parasite in parasites.items():
        allowed = parasite.get('hosts')
        host_proteins = set().union(*(valid_proteins[host] for host in hosts
                                      if allowed is None or int(host) in allowed))
        targets[int(taxid)] = (host_proteins & reachable[lifestyles[int(taxid)]]
                               & infected[int(taxid)])

    return targets


def get_parasite_lifestyles(config_file, known_lifestyles, default_lifestyle):
    '''
    Where each parasite of the configuration sits relative to the host cell, which
    decides which host proteins it is in a position to reach.
    '''
    parasites = utils.read_config(filepath=config_file, field='parasites')
    lifestyles = {}
    for taxid, parasite in parasites.items():
        lifestyle = str(parasite.get('lifestyle', '')).strip().lower()
        if lifestyle not in known_lifestyles:
            print(f"  WARNING: {parasite.get('label', taxid)} has no usable lifestyle "
                  f"({parasite.get('lifestyle')!r}); filtering it as {default_lifestyle}")
            lifestyle = default_lifestyle
        lifestyles[int(taxid)] = lifestyle

    return lifestyles


def host_lifestyles(config_file, taxid, lifestyles):
    '''The lifestyles that reach into one host: those of the parasites that infect it.'''
    parasites = utils.read_config(filepath=config_file, field='parasites')
    reaching = set()
    for parasite_taxid, parasite in parasites.items():
        hosts = parasite.get('hosts')
        if hosts is None or int(taxid) in hosts:
            reaching.add(lifestyles[int(parasite_taxid)])

    return reaching


def apply_deeploc_filter(config_file, valid_proteins, deeploc_dir, lifestyle_cutoffs,
                         default_lifestyle):
    '''
    Filter host proteins to the ones a parasite can reach, using DeepLoc 2 (Accurate)
    predictions, replacing the COMPARTMENTS plasma-membrane filter.
    '''
    hosts = utils.read_config(filepath=config_file, field='hosts')
    lifestyles = get_parasite_lifestyles(config_file, set(lifestyle_cutoffs), default_lifestyle)
    reachable = {lifestyle: set() for lifestyle in lifestyle_cutoffs}
    for taxid in hosts:
        reaching = host_lifestyles(config_file, taxid, lifestyles)
        matches = sorted(glob.glob(os.path.join(deeploc_dir, str(taxid), 'results_*.csv')))
        if not matches:
            print(f"  WARNING: no DeepLoc results for host {taxid} in {deeploc_dir}; "
                  "keeping its proteins unfiltered")
            for lifestyle in reaching:
                reachable[lifestyle].update(valid_proteins[taxid])
            continue

        df = pd.read_csv(matches[-1])
        per_lifestyle = {}
        for lifestyle in reaching:
            keep = pd.Series(False, index=df.index)
            for localisation, cutoff in lifestyle_cutoffs[lifestyle].items():
                keep = keep | (df[localisation] > cutoff)
            per_lifestyle[lifestyle] = set(df.loc[keep, 'Protein_ID'])

        kept = set().union(*per_lifestyle.values()) if per_lifestyle else set()
        valid_proteins[taxid] = {p: n for p, n in valid_proteins[taxid].items()
                                 if p in kept}
        for lifestyle, proteins in per_lifestyle.items():
            reachable[lifestyle].update(proteins & set(valid_proteins[taxid]))
        print(f"    taxid {taxid}: {len(valid_proteins[taxid])} proteins kept ("
              + ', '.join(f"{lifestyle} {len(reachable[lifestyle] & set(valid_proteins[taxid]))}"
                          for lifestyle in sorted(per_lifestyle)) + ")")

    return reachable


def get_secretome_predictions(config_file, secretome_dir, valid_proteins):
    '''
    Filter out proteins that are not secreted or membrane from the list of parasite
    proteins
    '''
    parasites = utils.read_config(filepath=config_file, field='parasites')
    for parasite in parasites:
        filepath = os.path.join(secretome_dir, str(parasite)+'.fasta')
        sequences = utils.read_fasta(filepath)
        filter_out_ids = utils.filter_sequences(sequences, valid_proteins[parasite])
        for k in filter_out_ids:
            valid_proteins[parasite].pop(k, None)

    return valid_proteins
