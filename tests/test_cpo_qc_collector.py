import json
import logging
import os
import signal
import subprocess
import sys
import tempfile
import threading
import time
import unittest

import cpo_qc_collector.__main__ as main
import cpo_qc_collector.config
import cpo_qc_collector.core as core

RUN_1 = '240101_M00123_0001_000000000-ABCDE'
RUN_2 = '240102_M00123_0002_000000000-ABCDE'


class CollectorTestCase(unittest.TestCase):
    """
    Sets up an empty analysis dir, output dir and config in a temporary directory.
    """
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.dir = tmp.name
        self.config = {
            'analysis_by_run_dir': os.path.join(self.dir, 'analysis'),
            'output_dir': os.path.join(self.dir, 'output'),
        }
        os.makedirs(self.config['analysis_by_run_dir'])
        self.config_path = self.write('config.json', json.dumps(self.config))
        logging.disable(logging.CRITICAL)
        self.addCleanup(logging.disable, logging.NOTSET)

    def write(self, path, text='{}'):
        path = os.path.join(self.dir, path)
        os.makedirs(os.path.dirname(path), exist_ok=True)
        with open(path, 'w') as f:
            f.write(text)
        return path

    def read_output(self, *path):
        with open(os.path.join(self.config['output_dir'], *path)) as f:
            return json.load(f)

    def output_exists(self, *path):
        return os.path.exists(os.path.join(self.config['output_dir'], *path))

    def run_scan(self):
        config = cpo_qc_collector.config.load_config(self.config_path)
        return main.run_scan(self.config_path, config, threading.Event())


class TestFindLatestVersion(unittest.TestCase):
    def test_versions_are_compared_numerically(self):
        dirs = ['/a/x-v0.10-output', '/a/x-v0.2-output', '/a/x-v0.9.1-output']
        for order in (dirs, dirs[::-1]):
            self.assertEqual('/a/x-v0.10-output', core.find_latest_version(order))

    def test_no_dirs(self):
        self.assertIsNone(core.find_latest_version([]))


class TestScanInterval(CollectorTestCase):
    def test_scan_interval(self):
        self.assertEqual(10.0, main.get_scan_interval_seconds({'scan_interval_seconds': '10'}))
        for value in [0, -1, 'nan', 1e12, None, 'soon']:
            with self.subTest(value=value):
                self.assertEqual(3600.0, main.get_scan_interval_seconds({'scan_interval_seconds': value}))


class TestLogFile(CollectorTestCase):
    def test_log_file_is_appended_to_and_rotated(self):
        log_file = os.path.join(self.dir, 'logs', 'collector.log.jsonl')
        for _ in range(2):
            handler = main.make_log_handler(log_file, 1)
            handler.emit(logging.makeLogRecord({'msg': 'line'}))
            handler.close()
        with open(log_file) as f:
            self.assertEqual('line\nline\n', f.read())

        # A log that was last written on an earlier day is rotated, even if the
        # collector wasn't running at midnight. Only one rotated log is kept.
        two_days_ago = time.time() - 2 * 24 * 3600
        os.utime(log_file, (two_days_ago, two_days_ago))
        self.write('logs/collector.log.jsonl.2020-01-01', 'old')
        handler = main.make_log_handler(log_file, 1)
        handler.emit(logging.makeLogRecord({'msg': 'new'}))
        handler.close()
        with open(log_file) as f:
            self.assertEqual('new\n', f.read())
        rotated = [name for name in os.listdir(os.path.dirname(log_file)) if name != 'collector.log.jsonl']
        self.assertEqual(1, len(rotated))
        self.assertNotIn('collector.log.jsonl.2020-01-01', rotated)


class TestSignalHandlers(unittest.TestCase):
    def run_script(self, script):
        script = 'import logging, os, signal, sys, threading\nfrom cpo_qc_collector.__main__ import install_signal_handlers\n' + script
        result = subprocess.run(
            [sys.executable, '-W', 'ignore', '-c', script],
            cwd=os.path.dirname(os.path.dirname(os.path.abspath(__file__))), timeout=30)
        self.assertEqual(0, result.returncode)

    def test_signal_while_main_thread_is_logging_or_starting_to_wait(self):
        # It holds these locks at those times.
        self.run_script("""
class Handler(logging.Handler):
    def emit(self, record):
        logged_by_main_thread.append(threading.current_thread() is threading.main_thread())

logged_by_main_thread = []
handler = Handler()
logging.basicConfig(level=logging.INFO, handlers=[handler])
stop = install_signal_handlers()
with handler.lock, stop._cond:
    signal.raise_signal(signal.SIGTERM)
sys.exit(0 if stop.wait(10) and logged_by_main_thread == [False] else 1)
""")

    def test_signal_that_does_not_interrupt_waiting(self):
        # As happens if it arrives just before the main thread starts to wait. Blocking the signal in the
        # main thread has the same effect, since another thread receives it.
        self.run_script("""
stop = install_signal_handlers()
threading.Timer(0.2, os.kill, (os.getpid(), signal.SIGTERM)).start()
signal.pthread_sigmask(signal.SIG_BLOCK, [signal.SIGTERM])
sys.exit(0 if stop.wait(5) else 1)
""")


class TestDaemon(CollectorTestCase):
    def start(self):
        process = subprocess.Popen(
            [sys.executable, '-W', 'ignore', '-m', 'cpo_qc_collector', '--config', self.config_path],
            stderr=subprocess.PIPE, text=True)
        self.addCleanup(process.stderr.close)
        self.addCleanup(process.wait)
        self.addCleanup(process.kill)
        return process

    def test_logs_json_and_shuts_down_on_sigterm(self):
        process = self.start()
        entries = []
        for line in process.stderr:
            entries.append(json.loads(line))
            if entries[-1]['message']['event_type'] == 'scan_complete':
                process.send_signal(signal.SIGTERM)
        self.assertEqual(0, process.wait(timeout=30))
        self.assertEqual('shutdown_complete', entries[-1]['message']['event_type'])
        self.assertLessEqual({'timestamp', 'level', 'module', 'function_name', 'line_num'}, set(entries[0]))

    def test_failed_scan_does_not_stop_the_process(self):
        os.rmdir(self.config['analysis_by_run_dir'])
        process = self.start()
        for line in process.stderr:
            if json.loads(line)['message']['event_type'] == 'scan_failed':
                break
        time.sleep(0.2)
        self.assertIsNone(process.poll())

    def test_invalid_config_at_startup(self):
        self.write('config.json', '{')
        self.assertEqual(1, self.start().wait(timeout=30))


FASTP_COLUMNS = [
    'sample_id',
    *(f'{metric}_{when}_filtering' for when in ('before', 'after') for metric in (
        'total_reads', 'total_bases', 'read1_mean_length', 'read2_mean_length',
        'q20_bases', 'q30_bases', 'q20_rate', 'q30_rate', 'gc_content')),
    'adapter_trimmed_reads',
    'adapter_trimmed_bases',
]


class TestCollect(CollectorTestCase):
    def add_run(self, run_id, analysis_type='short'):
        self.write(f'analysis/{run_id}/{analysis_type}/plasmid-screen-v0.1-output/analysis_complete.json')

    def add_fastp(self, run_id, version, total_bases):
        self.write(
            f'analysis/{run_id}/short/routine-assembly-v{version}-output/S1/S1_fastp.csv',
            ','.join(FASTP_COLUMNS) + '\n' + ','.join(['S1'] + [str(total_bases)] * (len(FASTP_COLUMNS) - 1)) + '\n')

    def test_collects_from_the_latest_version(self):
        self.add_run(RUN_1)
        for version, total_bases in [('0.9', 9), ('0.10', 10), ('0.2', 2)]:
            self.add_fastp(RUN_1, version, total_bases)
        self.run_scan()
        self.assertEqual(
            [{'library_id': 'S1', 'assembly_type': 'short', 'num_bases_short': 10}],
            self.read_output('library-qc', RUN_1 + '_short_library_qc.json'))
        self.assertEqual(
            [{'run_id': RUN_1, 'sequencer_type': 'miseq', 'analysis_type': 'short'}],
            self.read_output('sequencing_runs.json'))

    def listed_runs(self):
        return [(run['run_id'], run['sequencer_type'], run['analysis_type']) for run in self.read_output('sequencing_runs.json')]

    def test_collected_runs_stay_listed(self):
        self.add_run(RUN_1)
        self.add_fastp(RUN_1, '0.1', 5)
        self.run_scan()
        self.assertEqual([(RUN_1, 'miseq', 'short')], self.listed_runs())

        self.config['excluded_runs_list'] = self.write('excluded.csv', RUN_1 + '\n')
        self.write('config.json', json.dumps(self.config))
        self.run_scan()
        self.assertEqual([(RUN_1, 'miseq', 'short')], self.listed_runs())

        # Moved on to a new analysis dir
        self.config['analysis_by_run_dir'] = os.path.join(self.dir, 'new-analysis')
        os.makedirs(self.config['analysis_by_run_dir'])
        self.write('config.json', json.dumps(self.config))
        self.run_scan()
        self.assertEqual([(RUN_1, 'miseq', 'short')], self.listed_runs())

        # Taken off the site
        os.remove(os.path.join(self.config['output_dir'], 'library-qc', RUN_1 + '_short_library_qc.json'))
        self.run_scan()
        self.assertEqual([], self.listed_runs())

    def test_lists_each_collected_analysis_type_in_date_order(self):
        i100_run = '20231201_SH00123_0001_ASC2139476-SC3'
        nanopore_run = '20240301_1200_X1_FAX12345_abcdef12'
        for path in [
            f'plasmid-qc/{nanopore_run}_long_plasmid_qc.json',
            f'library-qc/{RUN_1}_hybrid_library_qc.json',
            f'library-qc/{RUN_1}_short_library_qc.json',
            f'plasmid-qc/{RUN_1}_short_plasmid_qc.json',
            f'library-qc/{i100_run}_short_library_qc.json',
            f'library-qc/{RUN_2}_short_library_qc.json.tmp',
            'library-qc/test_short_library_qc.json',
        ]:
            self.write('output/' + path, '[]')
        # Analyzed, but there's nothing to collect
        self.add_run(RUN_2, 'long')
        self.run_scan()
        self.assertEqual([
            (i100_run, 'i100', 'short'),
            (RUN_1, 'miseq', 'short'),
            (RUN_1, 'miseq', 'hybrid'),
            (nanopore_run, 'nanopore', 'long'),
        ], self.listed_runs())

    def test_long_analysis_without_assembly_output(self):
        self.add_run(RUN_1, 'long')
        core.create_output_dirs(self.config)
        core.collect_outputs(self.config, {
            'path': os.path.join(self.config['analysis_by_run_dir'], RUN_1),
            'sequencer_type': 'miseq',
            'analysis_type': 'long',
        })
        self.assertFalse(self.output_exists('library-qc', RUN_1 + '_long_library_qc.json'))

    def test_missing_metrics_are_retried(self):
        library_qc = ('library-qc', RUN_1 + '_short_library_qc.json')
        plasmid_qc = ('plasmid-qc', RUN_1 + '_short_plasmid_qc.json')
        self.add_run(RUN_1)
        self.write(f'analysis/{RUN_1}/short/routine-assembly-v0.1-output/pipeline_info.txt', '')
        self.run_scan()
        self.assertFalse(self.output_exists(*library_qc))
        self.assertFalse(self.output_exists(*plasmid_qc))

        self.add_fastp(RUN_1, '0.1', 5)
        # A report with a header but no resistance genes is a real (empty) result.
        self.write(f'analysis/{RUN_1}/short/plasmid-screen-v0.1-output/S1/S1_resistance_gene_report.tsv', 'sample_id\n')
        self.run_scan()
        self.assertEqual(['S1'], [record['library_id'] for record in self.read_output(*library_qc)])
        self.assertEqual([], self.read_output(*plasmid_qc))

    def test_failure_in_one_run_does_not_stop_the_scan(self):
        self.add_run(RUN_1)
        self.write(f'analysis/{RUN_1}/short/routine-assembly-v0.1-output/S1/S1_fastp.csv', 'wrong_header\nS1\n')
        self.add_run(RUN_2)
        self.add_fastp(RUN_2, '0.1', 5)
        self.run_scan()
        self.assertFalse(self.output_exists('library-qc', RUN_1 + '_short_library_qc.json'))
        self.assertTrue(self.output_exists('library-qc', RUN_2 + '_short_library_qc.json'))


class TestProjects(CollectorTestCase):
    def test_projects_definition_file(self):
        self.config['projects_definition_file'] = self.write(
            'projects.csv',
            'samplesheet_project_id,translated_project_id,project_species_name,project_species_taxid,fixed_genome_size,genome_size_mb\n'
            'p1,cpo,Escherichia coli,562,True,5.0\n')
        self.write('config.json', json.dumps(self.config))
        projects = cpo_qc_collector.config.load_config(self.config_path)['projects']
        self.assertEqual({'p1', 'cpo'}, set(projects))
        self.assertEqual(5.0, projects['cpo']['genome_size_mb'])
        self.assertTrue(projects['cpo']['fixed_genome_size'])


if __name__ == '__main__':
    unittest.main()
