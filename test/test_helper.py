import unittest
import math
import os
import sys
import threading
import time
sys.path.insert(0, os.path.join(os.path.dirname(sys.path[0]), "src"))
from resdy import helper

class Test_Helper(unittest.TestCase):
    def test_download_tool(self):
        tool = helper.get_download_tool()

    def test_require_biobox(self):
        # biobox before 2.0 has no Xlink.get_half_sphere, which DAS calls
        module = lambda version: type('biobox', (), {'__version__': version})
        for old in ('1.1.5', '1.1.4', '1.0.2', '0.9'):
            with self.assertRaises(ImportError):
                helper.require_biobox(module(old))
        for new in ('2.0', '2.0.0', '2.1.0'):
            helper.require_biobox(module(new))
        # a mocked module, as in the documentation build, has no string version
        helper.require_biobox(type('mock', (), {'__version__': object()}))


class Test_Run_With_Timeout(unittest.TestCase):
    '''
    The functions given to the workers are taken from the standard library, so that a worker
    can import them however this file is run: math.sqrt returns, int raises on text that is
    not a number, time.sleep takes as long as it is told, and os._exit ends the process.
    '''

    def setUp(self):
        self.context = helper.parallel_context()

    def test_results_are_in_the_order_of_the_items(self):
        outcomes = helper.run_with_timeout(math.sqrt, [4.0, 9.0, 16.0, 25.0], n_workers=2,
                                           timeout=60, context=self.context)
        self.assertEqual(outcomes, [('ok', 2.0), ('ok', 3.0), ('ok', 4.0), ('ok', 5.0)])

    def test_an_error_in_one_item_does_not_stop_the_others(self):
        outcomes = helper.run_with_timeout(int, ['7', 'seven', '9'], n_workers=2,
                                           timeout=60, context=self.context)
        self.assertEqual(outcomes[0], ('ok', 7))
        self.assertEqual(outcomes[2], ('ok', 9))
        self.assertEqual(outcomes[1][0], 'error')
        self.assertIn('ValueError', outcomes[1][1])

    def test_an_item_over_its_time_limit_is_stopped_and_the_others_return(self):
        start = time.time()
        outcomes = helper.run_with_timeout(time.sleep, [0.1, 600, 0.1], n_workers=3,
                                           timeout=5, context=self.context)
        elapsed = time.time() - start
        self.assertEqual(outcomes, [('ok', None), ('timeout', None), ('ok', None)])
        # far less than the 600 s the second item asked for
        self.assertLess(elapsed, 120)

    def test_a_worker_that_ends_is_reported_and_the_pool_can_be_used_again(self):
        outcomes = helper.run_with_timeout(os._exit, [3], n_workers=1, timeout=60,
                                           context=self.context)
        self.assertEqual(outcomes, [('died', None)])
        outcomes = helper.run_with_timeout(math.sqrt, [4.0], n_workers=1, timeout=60,
                                           context=self.context)
        self.assertEqual(outcomes, [('ok', 2.0)])

    def test_on_result_is_called_once_per_item_in_the_main_thread(self):
        seen = []
        main_thread = threading.current_thread()

        def on_result(index, status, value):
            seen.append((index, status, value, threading.current_thread() is main_thread))

        outcomes = helper.run_with_timeout(int, ['1', 'one', '3'], n_workers=2, timeout=60,
                                           context=self.context, on_result=on_result)
        self.assertEqual(sorted(index for index, _, _, _ in seen), [0, 1, 2])
        for index, status, value, in_main_thread in seen:
            self.assertTrue(in_main_thread)
            self.assertEqual((status, value), outcomes[index])

    def test_no_time_limit_and_no_replacement_of_workers(self):
        outcomes = helper.run_with_timeout(math.sqrt, [1.0, 4.0, 9.0], n_workers=2,
                                           timeout=None, context=self.context, max_tasks=None)
        self.assertEqual(outcomes, [('ok', 1.0), ('ok', 2.0), ('ok', 3.0)])

    def test_a_worker_is_replaced_after_max_tasks(self):
        # eight items on one worker that is replaced after every two
        outcomes = helper.run_with_timeout(math.sqrt, [4.0] * 8, n_workers=1, timeout=60,
                                           context=self.context, max_tasks=2)
        self.assertEqual(outcomes, [('ok', 2.0)] * 8)

    def test_no_items(self):
        outcomes = helper.run_with_timeout(math.sqrt, [], n_workers=2, timeout=60,
                                           context=self.context)
        self.assertEqual(outcomes, [])


if __name__ == "__main__":
    unittest.main()
