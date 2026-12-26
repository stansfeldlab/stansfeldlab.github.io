import unittest

import datetime

from next_week import ROOM, choose, machines, running, tried, wednesdays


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

    def test_two_full_fill_batches_leave_room_for_a_screen(self):
        self.assertEqual(machines('MemProtMD fill: 9m1u', 20), 7)
        self.assertEqual(machines('MemProtMD fill: 9m1u', 3), 3)
        self.assertEqual(machines('MemProtMD fill: 9m1u', 0), 7)
        self.assertEqual(machines('MemProtMD systems: 9s16', 40), 10)
        self.assertGreaterEqual(20 - 2 * machines('MemProtMD fill: x', 20), ROOM)

    def test_choose(self):
        dates = ['2026-07-29', '2026-07-22', '2026-07-15']
        done = {'2026-07-29': ['success'], '2026-07-22': ['failure']}
        self.assertEqual(choose(dates, done, 0, 20, 1)[0], ['2026-07-22'])       # one failure: tried again
        self.assertEqual(choose(dates, done, 0, 20, 2)[0], ['2026-07-22', '2026-07-15'])
        self.assertEqual(choose(dates, {**done, '2026-07-22': ['failure', 'failure']}, 0, 20, 1)[0], ['2026-07-15'])
        self.assertEqual(choose(dates, done, 3, 20, 1)[0], [])                       # enough screens are running
        self.assertEqual(choose(dates, done, 0, 3, 1)[0], [])                    # the machines are busy
        self.assertEqual(choose(dates, {d: ['success'] for d in dates}, 0, 20, 1), ([], 'every week is screened'))


if __name__ == '__main__':
    unittest.main()
