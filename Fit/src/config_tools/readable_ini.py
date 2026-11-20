"""Readable physics sections resolved into the maintained INI parser's fields.

This only maps user controls. All physics validation and likelihood generation
remain in the existing parser and builders.
"""


def resolve_readable_sections(config):
    def put(section, key, value, origin):
        if not config.has_section(section):
            config.add_section(section)
        if config.has_option(section, key):
            raise ValueError(f"{origin}: also supplied as [{section}].{key}; specify once")
        config.set(section, key, value)

    def move(section, key, destination, target):
        if config.has_option(section, key):
            value = config.get(section, key)
            config.remove_option(section, key)
            put(destination, target, value, f"[{section}].{key}")

    move('fit', 'topology', 'fit', 'profile')
    move('fit', 'reco', 'fit', 'reconstruction')
    for topology in ('ttbar', 'zll'):
        section = topology + '_samples'
        if not config.has_section(section):
            continue
        keys = {'nominal', 'alternative', 'backgrounds', 'data'}
        keys |= {'calibrated', 'fixed'} if topology == 'ttbar' else {'yields', 'templates'}
        unknown = set(config[section]) - keys
        if unknown:
            raise ValueError(f"[{section}]: unknown keys {sorted(unknown)}")
        for key in tuple(config[section]):
            move(section, key, 'samples', topology + '_' + key)
        config.remove_section(section)

    def map_section(section, destination, mapping):
        if not config.has_section(section):
            return
        unknown = set(config[section]) - set(mapping)
        if unknown:
            raise ValueError(f"[{section}]: unknown keys {sorted(unknown)}")
        for key in tuple(config[section]):
            move(section, key, destination, mapping[key])
        config.remove_section(section)

    map_section('regions', 'ttbar', {
        'blep_selection': 'blep_selection', 'blep_complement': 'blep_complement',
        'blep_tagging_reference': 'blep_tagging_reference'})
    map_section('normalisation.blep', 'ttbar', {
        key: f'blep_{flavour}_{suffix}'
        for flavour in ('bottom', 'charm', 'light')
        for key, suffix in ((flavour, 'rate'), (flavour + '_pt_bins', 'bins'))})
    section = 'normalisation.wprobe'
    if config.has_section(section):
        if not config.has_option(section, 'model'):
            raise ValueError(f'[{section}].model is required')
        model = config.get(section, 'model').strip()
        choices = {'shared_lcl': 'fixed', 'one_charm_ratio': 'one_charm_ratio'}
        if model not in choices:
            raise ValueError(f'[{section}].model: choose {sorted(choices)}; historical syntax requires the explicit legacy loader')
        config.remove_option(section, 'model')
        put('ttbar', 'wprobe_rate', 'per_pt_pair', f'[{section}].model')
        put('ttbar', 'wprobe_composition', choices[model], f'[{section}].model')
        map_section(section, 'ttbar', {
            **{f: f'wprobe_{f}_rate' for f in ('lcl', 'pair', 'one_charm', 'lb', 'bl', 'bb', 'cb')},
            'charm_pt_bins': 'wprobe_charm_bins'})
    section = 'normalisation.zll'
    if config.has_section(section):
        if not config.has_option(section, 'model'):
            raise ValueError(f'[{section}].model is required')
        model = config.get(section, 'model').strip()
        choices = {'independent_flavours': ('per_flavour_pt', 'fixed'),
                   'heavy_to_light_ratios': ('shared_rate_pt', 'heavy_to_light_ratios')}
        if model not in choices:
            raise ValueError(f'[{section}].model: choose {sorted(choices)}; historical syntax requires the explicit legacy loader')
        config.remove_option(section, 'model')
        for key, value in zip(('rate', 'composition'), choices[model]):
            put('zll', key, value, f'[{section}].model')
        map_section(section, 'zll', {
            **{f: f + '_rate' for f in ('bottom', 'charm', 'light')},
            **{f + '_pt_bins': f + '_bins' for f in ('bottom', 'charm', 'light')},
            'common': 'common_rate', 'c_over_l': 'c_over_l', 'b_over_l': 'b_over_l'})

    def split(name, keys, destination, enabled_values, mapping=None, constants=None):
        section = 'region_split.' + name
        if not config.has_section(section):
            return
        profile = config.get('fit', 'profile', fallback='')
        if profile not in (destination, 'combined'):
            raise ValueError(f'[{section}] requires topology including {destination}')
        unknown = set(config[section]) - ({'enabled'} | set(keys))
        if unknown:
            raise ValueError(f'[{section}]: unknown keys {sorted(unknown)}')
        enabled = config.get(section, 'enabled', fallback='').strip()
        if enabled not in ('true', 'false'):
            raise ValueError(f'[{section}].enabled: expected true or false')
        if enabled == 'false':
            controlled = set(enabled_values) | set((mapping or {}).values())
            if any(config.has_option(destination, key) for key in controlled):
                raise ValueError(f'[{section}]: disabled split also supplied in [{destination}]; specify once')
            if set(config[section]) != {'enabled'}:
                raise ValueError(f'[{section}]: settings supplied for a disabled split')
            # A false tight split must explicitly suppress the existing HIER3 flag.
            if name == 'zll_tight':
                put(destination, 'hier3', 'false', section)
            config.remove_section(section)
            return
        for key, expected in (constants or {}).items():
            if config.has_option(section, key):
                try:
                    value = float(config.get(section, key))
                except ValueError:
                    raise ValueError(f'[{section}].{key}: expected {expected}') from None
                if value != expected:
                    raise ValueError(f'[{section}].{key}: only the validated source threshold {expected} is supported')
        for key, value in enabled_values.items():
            put(destination, key, value, section)
        for key, target in (mapping or {}).items():
            if not config.has_option(section, key):
                raise ValueError(f'[{section}].{key} is required')
            put(destination, target, config.get(section, key), section)
        config.remove_section(section)

    split('blep_mlb', {'edges'}, 'ttbar', {}, {'edges': 'blep_mlb_bins'})
    split('blep_cvsb', {'threshold', 'parents', 'selection'}, 'ttbar', {},
          {'threshold': 'blep_cvsb_threshold', 'parents': 'blep_cvsb_parents',
           'selection': 'blep_cvsb_selection'})
    split('wprobe_raw_gn2', {'threshold'}, 'ttbar',
          {'wprobe_raw_gn2_parents': '65x100, 100x65'}, constants={'threshold': 6})
    split('zll_cvslight', {'threshold', 'parents', 'pt_bins'}, 'zll', {},
          {'threshold': 'cvs_light_threshold', 'parents': 'cvs_light_parents',
           **({'pt_bins': 'cvs_light_bins'} if config.has_option('region_split.zll_cvslight', 'pt_bins') else {})})
    split('zll_tight', {'raw_gn2_threshold'}, 'zll', {'hier3': 'true'},
          constants={'raw_gn2_threshold': 3.5})
