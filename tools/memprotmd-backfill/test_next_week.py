import unittest

from next_week import choose, tried, wednesdays


class T(unittest.TestCase):
    def test_wednesdays_newest_first(self):
        import datetime
        w = wednesdays(datetime.date(2026, 7, 1), datetime.date(2026, 7, 29))
        self.assertEqual(w, ['2026-07-29', '2026-07-22', '2026-07-15', '2026-07-08', '2026-07-01'])

    def test_tried_reads_the_run_names(self):
        runs = [['completed', 'success', 'MemProtMD weekly: 2026-07-29'],
                ['completed', 'failure', 'MemProtMD weekly: 2026-07-22 2026-07-15'],
                ['in_progress', '', 'MemProtMD weekly: 2026-07-08']]
        self.assertEqual(tried(runs), {'2026-07-29': ['success'], '2026-07-22': ['failure'],
                                       '2026-07-15': ['failure'], '2026-07-08': ['in_progress']})

    def test_choose(self):
        dates = ['2026-07-29', '2026-07-22', '2026-07-15']
        done = {'2026-07-29': ['success'], '2026-07-22': ['failure']}
        self.assertEqual(choose(dates, done, False, 20, 1)[0], ['2026-07-22'])       # one failure: tried again
        self.assertEqual(choose(dates, done, False, 20, 2)[0], ['2026-07-22', '2026-07-15'])
        self.assertEqual(choose(dates, {**done, '2026-07-22': ['failure', 'failure']}, False, 20, 1)[0], ['2026-07-15'])
        self.assertEqual(choose(dates, done, True, 20, 1)[0], [])                    # a screen is running
        self.assertEqual(choose(dates, done, False, 3, 1)[0], [])                    # the machines are busy
        self.assertEqual(choose(dates, {d: ['success'] for d in dates}, False, 20, 1), ([], 'every week is screened'))


if __name__ == '__main__':
    unittest.main()
