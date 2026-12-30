"""V42 同图均值筛选。直接导入新脚本，覆盖单次判定、逐指标隔离和最终交付表格。"""
import contextlib
import io
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'SEM_0830_0831_compare_V42_bundle'))
import sem_before_after_compare_0831_V42 as sem

np, pd = sem.np, sem.pd
GAP = 'tip_to_tip_y_nm'


def measured_rows(pattern, xs, ys, stage='single', region=2, name='1.png'):
    result = []
    for i, (x, y) in enumerate(zip(xs, ys), 1):
        result.append(dict(stage=stage, stage_zh=sem.V32_STAGE_ZH[stage],
                           condition='007', condition_label='Condition 007', image=name,
                           pair_key=f'C007_R{region}_{pattern}', region=region, object_id=i,
                           pattern=pattern, pattern_zh=sem.V32_PATTERN_ZH[pattern],
                           used_for_statistics=True, center_image_x_px=30*i, center_image_y_px=50.,
                           x_width_nm=x, y_height_nm=y if pattern != 'trench' else math.nan,
                           tip_gap_y_nm=y if pattern == 'trench' else math.nan))
    return result


class MeanFilterTests(unittest.TestCase):
    def apply_limits(self, rows, specs):
        status = dict(status='OK', n_measurements=len(rows))
        rejects = []
        sem._v42_filter_image_metrics(rows, status, rejects, rows[0]['pattern'], sem._v42_mean_filters(specs))
        return status, rejects

    def test_cli_default_off_percent_fraction_and_repeat(self):
        parser = sem._v32_build_parser()
        self.assertEqual(sem._v42_mean_filters(parser.parse_args([]).image_mean_filters), {})
        args = parser.parse_args(['--image-mean-filter', GAP, '--image-mean-filter', 'slot_y_length_nm=15%',
                                  '--image-mean-filter', 'via_x_width_nm=0.05'])
        self.assertEqual(sem._v42_mean_filters(args.image_mean_filters),
                         {GAP: .2, 'slot_y_length_nm': .15, 'via_x_width_nm': .05})
        self.assertEqual(sem._v42_mean_filters([GAP+'=20%']), {GAP: .2})

    def test_invalid_or_duplicate_specs_rejected_before_output(self):
        for items in (['x_width_nm'], [GAP, GAP+'=30%'], [''], *([GAP+'='+s] for s in
                      ('NaN', 'inf', '-10%', '1.01', '101%', '20', '20%%', '', 'abc'))):
            with self.subTest(items=items), self.assertRaises(ValueError):
                sem.main_v42(image_mean_filters=items, input_root=ROOT/'missing')

    def test_non_recursive_mean_includes_outlier_and_preserves_other_dimension(self):
        rows = measured_rows('trench', [8, 9, 10, 100], [80, 80, 110, 130])
        status, rejects = self.apply_limits(rows, [GAP+'=20%'])
        # 初始均值 100。保留的 110 相对新均值 90 已超过 20%，不得再次剔除。
        self.assertEqual(status[GAP+'_reference_mean_nm'], 100)
        self.assertEqual(status[GAP+'_retained_n'], 3)
        self.assertEqual([r['tip_gap_y_nm'] for r in rows[:3]], [80, 80, 110])
        self.assertTrue(math.isnan(rows[3]['tip_gap_y_nm']))
        self.assertEqual(rows[3]['x_width_nm'], 100)
        self.assertTrue(rows[3]['used_for_statistics'])
        self.assertEqual(len(rejects), 1)
        rec = rejects[0]
        self.assertEqual((rec['object_id'], rec['metric'], rec['original_value_nm'], rec['reference_mean_nm'],
                          rec['reference_n'], rec['deviation_fraction'], rec['threshold_fraction']),
                         (4, GAP, 130, 100, 4, .3, .2))
        metrics = sem._v32_build_image_metrics(pd.DataFrame(rows)).set_index('metric')
        self.assertEqual(metrics.at[GAP, 'mean_nm'], 90)
        self.assertAlmostEqual(metrics.at[GAP, 'std_nm'], np.std([80, 80, 110], ddof=1))
        self.assertEqual(metrics.at['trench_width_nm', 'n'], 4)

    def test_both_boundaries_are_inclusive_even_with_decimal_rounding(self):
        rows = measured_rows('trench', [1]*4, [.079, .08, .12, .121])
        _, rejects = self.apply_limits(rows, [GAP])
        self.assertEqual([r['object_id'] for r in rejects], [1, 4])

    def test_no_minimum_count_missing_values_and_zero_threshold(self):
        for ys, expected_count, rejected in (([math.nan, None], 0, 0), ([math.nan, 40], 1, 0),
                                             ([1, 2], 2, 2), ([10, 10], 2, 0)):
            rows = measured_rows('trench', [1]*len(ys), ys)
            status, rejects = self.apply_limits(rows, [GAP+'=0%'])
            self.assertEqual(status[GAP+'_reference_n'], expected_count)
            self.assertEqual(len(rejects), rejected)
        rows = measured_rows('trench', [1, 1], [40, 60])
        self.assertEqual(self.apply_limits(rows, [GAP])[1], [])

    def test_all_six_metrics_isolated_by_pattern_and_column(self):
        for pattern, specs in sem.V32_METRIC_SPECS.items():
            for column, metric, _ in specs:
                for actual in sem.V32_PATTERN_SEQUENCE:
                    with self.subTest(metric=metric, actual=actual):
                        rows = measured_rows(actual, [10, 10, 16], [50, 50, 80])
                        status, rejects = self.apply_limits(rows, [metric])
                        self.assertEqual(len(rejects), int(pattern == actual))
                        for src, key, _ in sem.V32_METRIC_SPECS[actual]:
                            self.assertEqual(math.isnan(rows[-1][src]), key == metric)

    def test_two_rules_independent_original_means_and_existing_rejections(self):
        rows = measured_rows('via', [80, 80, 110, 130], [70, 105, 110, 115])
        status, rejects = {}, [dict(reject_id=1, reason_code='existing')]
        sem._v42_filter_image_metrics(rows, status, rejects, 'via',
                                      {'via_y_height_nm': .15, 'via_x_width_nm': .2})
        self.assertEqual([r['reject_id'] for r in rejects], [1, 2, 3])
        self.assertEqual({r['object_id'] for r in rejects[1:]}, {1, 4})
        self.assertEqual(status['n_rejected_total'], 3)
        for r in rejects[1:]:
            self.assertEqual((r['reference_n'], r['reference_mean_nm']), (4, 100))
        self.assertEqual(status['n_measurements'], 4)

    def test_all_values_removed_keeps_positions_without_fabricating_measurements(self):
        rows = measured_rows('slot', [20, 40], [120, 240])
        status, rejects = self.apply_limits(rows, ['slot_x_width_nm', 'slot_y_length_nm'])
        self.assertEqual(len(rejects), 4)
        self.assertEqual(status['n_measurements'], 0)
        self.assertEqual(status['status'], 'CHECK_NO_VALID_MEASUREMENT_AFTER_MEAN_FILTER')
        self.assertFalse(any(r['used_for_statistics'] for r in rows))
        self.assertTrue(sem._v32_build_image_metrics(pd.DataFrame(rows)).empty)
        self.assertTrue(sem._v35_build_sample_summary(pd.DataFrame(rows)).empty)


class ExportTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)

    def make_input(self, stage, count=1):
        folder = self.root/stage/'007'
        folder.mkdir(parents=True)
        for i in range(1, count+1):
            (folder/f'{i}.png').touch()
            (folder/f'{i}.txt').write_text('PixelSize=1')
        return folder

    @staticmethod
    def worker(**job):
        pattern, region, stage = job['public_pattern'], job['region'], job['stage']
        ys = [80, 80, 110, 130] if region == 2 and stage != 'after' else [195, 200, 205, 200]
        rows = measured_rows(pattern, [10, 10, 10, 10], ys, stage, region, job['image_path'].name)
        return rows, dict(stage=stage, status='OK', n_measurements=len(rows)), [], job['v25_pattern_key'], []

    def run_pipeline(self, **kwargs):
        with contextlib.redirect_stdout(io.StringIO()), \
                patch.object(sem, '_v32_process_image_with_timeout', side_effect=self.worker):
            return sem.main_v42(**kwargs)

    def test_single_separates_regions_then_pools_and_plots_retained_values(self):
        self.make_input('input', 4)
        with patch.object(sem, '_v35_save_single_plots') as plots:
            out = self.run_pipeline(input_root=self.root/'input', image_mean_filters=[GAP])
        image, sample, _ = plots.call_args.args
        self.assertEqual(image.loc[image.metric == GAP, 'mean_nm'].tolist(), [90, 200])
        self.assertEqual(sample.loc[sample.metric == GAP, 'n'].tolist(), [7])
        summary = pd.read_csv(out['sample_summary']).set_index('metric')
        self.assertAlmostEqual(summary.at[GAP, 'mean_nm'], (270+800)/7)
        self.assertEqual(summary.at['trench_width_nm', 'n'], 8)
        self.assertEqual(summary.at['via_y_height_nm', 'n'], 4)
        self.assertEqual(summary.at['slot_y_length_nm', 'n'], 4)

    def test_compare_stages_independent_filtered_delta_blank_other_axis_matches(self):
        for stage in ('before', 'after'):
            self.make_input(stage)
        with patch.object(sem, '_v32_save_pair_plots') as plots:
            out = self.run_pipeline(before_root=self.root/'before', after_root=self.root/'after',
                                    image_mean_filters=[GAP])
        for key in ('image_pair_comparison', 'overall_comparison'):
            gap = pd.read_csv(out[key]).set_index('metric').loc[GAP]
            self.assertEqual((gap.before_n, gap.after_n, gap.delta_after_minus_before_nm), (3, 4, 110))
        self.assertEqual(plots.call_args.args[0].set_index('metric').at[GAP, 'before_mean_nm'], 90)
        objects = pd.read_csv(out['object_comparison'])
        obj = objects[objects.before_object_id == 4].set_index('metric')
        self.assertTrue(math.isnan(obj.at[GAP, 'before_nm']))
        self.assertTrue(math.isnan(obj.at[GAP, 'delta_after_minus_before_nm']))
        self.assertEqual(obj.at[GAP, 'after_nm'], 200)
        self.assertEqual(obj.at['trench_width_nm', 'delta_after_minus_before_nm'], 0)
        self.assertEqual(pd.read_csv(out['rejected_objects']).stage.tolist(), ['before'])

    def test_default_off_leaves_values_and_columns_unchanged(self):
        self.make_input('input')
        with patch.object(sem, '_v35_save_single_plots'):
            out = self.run_pipeline(input_root=self.root/'input')
        objects = pd.read_csv(out['all_objects'])
        self.assertNotIn('mean_filter_rejected_metrics', objects)
        self.assertEqual(objects.tip_gap_y_nm.tolist(), [80, 80, 110, 130])
        self.assertEqual(pd.read_csv(out['image_metrics']).set_index('metric').at[GAP, 'mean_nm'], 100)
        self.assertFalse(json.loads(out['settings'].read_text())['image_mean_filter']['enabled'])

    def test_compare_all_filtered_writes_readable_empty_statistics(self):
        for stage in ('before', 'after'):
            self.make_input(stage)

        def worker(**job):
            rows = measured_rows('trench', [10, 20], [40, 80], job['stage'])
            return rows, dict(stage=job['stage'], status='OK'), [], job['v25_pattern_key'], []

        with contextlib.redirect_stdout(io.StringIO()), \
                patch.object(sem, '_v32_process_image_with_timeout', side_effect=worker):
            out = sem.main_v42(before_root=self.root/'before', after_root=self.root/'after',
                               image_mean_filters=[GAP, 'trench_width_nm'])
        for key in ('image_metrics', 'image_pair_comparison', 'overall_comparison'):
            self.assertTrue(pd.read_csv(out[key]).empty)
        self.assertTrue(pd.read_csv(out['object_comparison']).delta_after_minus_before_nm.isna().all())
        self.assertEqual(json.loads(out['settings'].read_text())['accepted_object_count'], 0)
        self.assertEqual(len(pd.read_csv(out['rejected_objects'])), 8)
        self.assertFalse(list((out['excel'].parent/'plots').iterdir()))

    def test_real_cli_image_worker_annotation_and_excel(self):
        folder = self.make_input('样品')
        # 八个 60 nm 间距和一个 90 nm 间距，九个宽度均为 20 nm。
        image = np.full((400, 720), 165, np.uint8)
        for x in range(40, 720, 80):
            half = 45 if x == 360 else 30
            image[:200-half, x-10:x+10] = 60
            image[200+half:, x-10:x+10] = 60
        sem._imwrite_unicode_v19(folder/'1.png', sem.cv2.GaussianBlur(image, (0, 0), .9))
        out = self.root/'结果'
        result = subprocess.run([sys.executable, sem.__file__, '--input', str(folder.parent), '--output', str(out),
                                 '--image-mean-filter', GAP+'=20%', '--image-mean-filter', 'trench_width_nm=.15'],
                                capture_output=True, text=True, timeout=90)
        self.assertEqual(result.returncode, 0, result.stdout+result.stderr)
        status = pd.read_csv(out/'image_status.csv').iloc[0]
        self.assertEqual(status.status, 'OK', result.stdout)
        self.assertEqual(status.mean_filter_rejected_values, 1)
        self.assertTrue(pd.read_csv(out/'processing_errors.csv').empty)
        image = sem.cv2.imdecode(np.fromfile(status.annotated_path, dtype=np.uint8), sem.cv2.IMREAD_COLOR)
        self.assertTrue(np.any(image[190:210, 346:374, 2] > image[190:210, 346:374, 1]))
        metrics = pd.read_csv(out/'image_metric_summary.csv').set_index('metric')
        self.assertEqual((metrics.at[GAP, 'n'], metrics.at['trench_width_nm', 'n']), (8, 9))
        self.assertAlmostEqual(metrics.at[GAP, 'mean_nm'], 60., delta=.2)
        rejected = pd.read_csv(out/'rejected_objects.csv')
        audit = rejected[rejected.reason_code == 'image_mean_deviation_exceeded'].iloc[0]
        self.assertEqual((audit.metric, audit.object_id, audit.reference_n), (GAP, 5, 9))
        self.assertAlmostEqual(audit.original_value_nm, 90., delta=.2)
        self.assertAlmostEqual(audit.reference_mean_nm, 570/9, delta=.2)
        rule = json.loads((out/'settings.json').read_text())['image_mean_filter']
        self.assertEqual(rule['threshold_fractions'], {GAP: .2, 'trench_width_nm': .15})
        self.assertEqual((rule['passes'], rule['rejected_values']), (1, 1))
        book = out/'SEM_0830_0831_single_V42_results.xlsx'
        objects = pd.read_excel(book, sheet_name='all_objects').set_index('object_id')
        self.assertTrue(math.isnan(objects.at[5, 'tip_gap_y_nm']))
        self.assertAlmostEqual(objects.at[5, 'x_width_nm'], 20., delta=.2)
        self.assertEqual(objects.at[5, 'mean_filter_rejected_metrics'], GAP)
        self.assertEqual(pd.read_excel(book, sheet_name='image_metrics').set_index('metric').at[GAP, 'n'], 8)
        self.assertTrue((out/'plots'/f'ALL__trench__{GAP}__single.png').is_file())


if __name__ == '__main__':
    unittest.main()
