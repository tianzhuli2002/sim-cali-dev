"""Publish and validate additive inputs for exhaustive Base WMax partitions.

Ordinary Base/selected inputs remain available; Fit chooses parent or children.
All category and score geometry is owned by the existing projection functions.
"""
from b_enh_selections import built_wmax_categories
from selection_catalogue import wmax_partition_categories
from projection_core import (_write_histogram, validate_saved_projection,
                             _snapshot, _output_snapshot, _sum_snapshots, _assert_equal)
from ttbar_projection import (_ttbar_electron_single, _ttbar_blep_score_single,
                             _electron_category_root_region)


def configured_partitions(settings):
    return tuple(tuple(str(wp) for wp in entry)
                 for entry in settings.get('blep_wmax_partitions', ()))


def project_blep_wmax(source, output, is_data, partitions, edges,
                      score_splits=(), *, write=False):
    built_wmax_categories(partitions)
    if any(spec.selection != 'base' for spec in score_splits):
        raise ValueError('WMax bLep score projections require selection=base')

    def validate(destination, directory, region, name, hist):
        try:
            validate_saved_projection(destination, region, name, hist)
        finally:
            hist.Delete()

    writer = _write_histogram if write else validate
    count = 0
    checks = 0
    for partition in partitions:
        categories = wmax_partition_categories(partition)
        for category in categories:
            count += _ttbar_electron_single(
                source, output, edges, is_data, ('base',), category, partition,
                projection_writer=writer)
            count += _ttbar_blep_score_single(
                source, output, edges, is_data, score_splits, category, partition,
                projection_writer=writer)
        def validate_parent(destination, directory, region, name, hist):
            nonlocal checks
            try:
                children = []
                for category in categories:
                    child_region = _electron_category_root_region(region, category)
                    children.append(_output_snapshot(destination, child_region,
                                                     name.replace(region, child_region, 1)))
                _assert_equal(_snapshot(hist), _sum_snapshots(children),
                              f'Base = WMax children: {region}/{name}')
                checks += 1
            finally:
                hist.Delete()

        _ttbar_electron_single(source, output, edges, is_data, ('base',),
                               projection_writer=validate_parent)
        _ttbar_blep_score_single(source, output, edges, is_data, score_splits,
                                 projection_writer=validate_parent)
    return dict(histogram_objects=count, closure_checks=count+checks)
