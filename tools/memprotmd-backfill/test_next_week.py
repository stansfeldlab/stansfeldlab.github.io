import unittest

import datetime

from next_week import ROOM, SCREENS, as_many, choose, machines, running, tried, wednesdays, settle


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

    def test_a_hung_screen_stops_holding_the_backfill_up(self):
        now = datetime.datetime(2026, 12, 26, 17, 0, tzinfo=datetime.timezone.utc)
        fresh, hung = '2026-12-26T16:30:00Z', '2026-12-26T12:00:00Z'
        self.assertEqual(running([('in_progress', fresh)], now), 1)
        self.assertEqual(running([('in_progress', hung)], now), 0)
        self.assertEqual(running([('completed', fresh)], now), 0)
        self.assertEqual(running([('in_progress', hung), ('queued', fresh)], now), 1)

    def test_machines(self):
        self.assertEqual(machines(40), 10)
        self.assertEqual(machines(3), 3)
        self.assertEqual(machines(0), 10)
        self.assertGreaterEqual(20 - machines(40), ROOM)          # one run of builds leaves room for a screen

    def test_a_reported_week_is_done(self):
        run = ['completed', 'failure', 'MemProtMD weekly: 2026-05-27', '', '1']
        self.assertEqual(settle(run, lambda *a: [['success']])[1], 'success')
        self.assertEqual(settle([run[0], 'cancelled', *run[2:]], lambda *a: [['success']])[1], 'success')
        self.assertEqual(settle(run, lambda *a: [['skipped']])[1], 'failure')
        self.assertEqual(settle(run, lambda *a: [])[1], 'failure')

    def test_several_weeks_when_there_is_room(self):
        self.assertEqual(as_many(0, 30), 3)
        self.assertEqual(as_many(4, 30), 1)
        self.assertEqual(as_many(0, 2), 1)
        self.assertEqual(len(choose(['2026-07-29', '2026-07-22', '2026-07-15', '2026-07-08'], {}, 1, 30)[0]), 3)

    def test_choose(self):
        dates = ['2026-07-29', '2026-07-22', '2026-07-15']
        done = {'2026-07-29': ['success'], '2026-07-22': ['failure']}
        self.assertEqual(choose(dates, done, 0, 20, 1)[0], ['2026-07-22'])       # one failure: tried again
        self.assertEqual(choose(dates, done, 0, 20, 2)[0], ['2026-07-22', '2026-07-15'])
        self.assertEqual(choose(dates, {**done, '2026-07-22': ['failure', 'failure']}, 0, 20, 1)[0], ['2026-07-15'])
        self.assertEqual(choose(dates, done, SCREENS, 20, 1)[0], [])                       # enough screens are running
        self.assertEqual(choose(dates, done, 0, ROOM - 1, 1)[0], [])                    # the machines are busy
        self.assertEqual(choose(dates, {d: ['success'] for d in dates}, 0, 20, 1), ([], 'every week is screened'))

    def test_early_weeks_share_a_run(self):
        old = wednesdays(datetime.date(1999, 1, 6), datetime.date(1999, 6, 30))
        got = choose(old, {}, 0, 30, 2)[0]
        self.assertEqual([len(x.split()) for x in got], [8, 8])
        self.assertEqual(' '.join(got).split(), old[:16])
        got = choose(old, {old[0]: ['failure']}, 0, 30, 2)[0]
        self.assertEqual([len(x.split()) for x in got], [1, 8])          # the failed one by itself
        across = wednesdays(datetime.date(2009, 12, 16), datetime.date(2010, 1, 13))
        self.assertEqual([len(x.split()) for x in choose(across, {}, 0, 30, 3)[0]], [1, 1, 3])
        self.assertEqual(choose(['2012-01-04', '2011-12-28'], {}, 0, 30, 1)[0], ['2012-01-04'])


if __name__ == '__main__':
    unittest.main()
