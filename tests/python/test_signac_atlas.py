"""Offline unit tests for the Signac Atlas helper."""
import io
import threading
import time
import unittest
from unittest.mock import patch

import anndata
import grpc
import numpy as np
import pandas as pd
import signac_atlas as atlas


class RpcFailure(grpc.RpcError):
    def __init__(self, status):
        self.status = status

    def code(self):
        return self.status


class RpcCallFailure(RpcFailure, grpc.Call):
    """An RpcError that is also a grpc.Call, as raised by a real stub."""

    def details(self):
        return self.status.name

    def initial_metadata(self):
        return ()

    def trailing_metadata(self):
        return ()

    def is_active(self):
        return False

    def time_remaining(self):
        return None

    def cancel(self):
        return False

    def add_callback(self, callback):
        return False


_backoff = atlas._Throttle.backoff


def short_backoff(self, attempt, max_delay=60.0):
    """_Throttle.backoff with a short maximum delay."""
    return _backoff(self, attempt, max_delay=0.02)


class DirectStub:
    """Fake gRPC stub answering ListDenseVariantScores with two pages."""

    def __init__(self, scorer, fail_pages=0):
        self.scorer = scorer
        self.requests = []
        # number of second-page requests that fail with UNAVAILABLE
        self.fail_pages = fail_pages

    def ListDenseVariantScores(self, request, metadata=None):  # noqa: N802
        from alphagenome.data import genome
        from alphagenome.protos import atlas_service_pb2
        self.requests.append((request.interval.start, request.interval.end,
                              request.page_token, tuple(metadata or ())))
        if request.page_token and self.fail_pages > 0:
            self.fail_pages -= 1
            raise RpcCallFailure(grpc.StatusCode.UNAVAILABLE)
        interval = genome.Interval.from_proto(request.interval)
        positions = list(range(interval.start + 1, interval.end + 1))
        if request.page_token == '':
            page, token = positions[:1], 'more' if len(positions) > 1 else ''
        else:
            page, token = positions[1:], ''
        variant_scores = []
        for pos in page:
            for alt in 'CGT':
                variant = genome.Variant(interval.chromosome, pos, 'A', alt)
                score = atlas_service_pb2.DenseVariantScore(
                    variant_scorer=atlas_service_pb2.VariantScorerInfo(
                        name=self.scorer, is_signed=False),
                    shape=[1, 2],
                    scores=np.array([[pos, 0.5]], dtype=np.float32).tobytes())
                variant_scores.append(atlas_service_pb2.DenseVariantScores(
                    variant=variant.to_proto(), scores=[score]))
        return atlas_service_pb2.ListDenseVariantScoresResponse(
            variant_scores=variant_scores, next_page_token=token)


class DirectClient:
    """Fake AtlasClient exposing the private attributes the direct path uses."""

    def __init__(self, scorer='AVI_SCORE_FEATURE_IMPORTANCE', fail_pages=0):
        self.scorer = scorer
        self._stub = DirectStub(scorer, fail_pages=fail_pages)
        self._metadata = [('x-goog-api-key', 'key')]
        self.metadata_calls = 0

    def scorer_metadata(self):
        from alphagenome.atlas.atlas import ScorerMetadata
        self.metadata_calls += 1
        return {self.scorer: ScorerMetadata(
            name=self.scorer, is_signed=False,
            track_metadata=pd.DataFrame({'name': ['F1', 'F2']}, index=['0', '1']))}


class AtlasRegressions(unittest.TestCase):
    def test_direct_stub_path(self):
        client = DirectClient()
        result = atlas.query_interval_chunked(
            client, 'chr1', 1001, 1040, client.scorer,
            max_workers=1, max_retries=0)
        # two chunks (32 + 8 bp), each fetched in two pages
        self.assertEqual([r[:3] for r in client._stub.requests],
                         [(1000, 1032, ''), (1000, 1032, 'more'),
                          (1032, 1040, ''), (1032, 1040, 'more')])
        self.assertTrue(all('x-goog-fieldmask' in dict(r[3]) for r in
                            client._stub.requests))
        self.assertEqual(client.metadata_calls, 1)
        self.assertEqual(result.n_obs, 40 * 3)
        self.assertEqual(list(result.var['name']), ['F1', 'F2'])
        positions = sorted(v.position for v in result.obs['variant'])
        self.assertEqual(positions, sorted(list(range(1001, 1041)) * 3))
        self.assertTrue(np.allclose(
            sorted(result.X[:, 0]), sorted(positions)))
        frame = atlas.variants_to_frame(result)
        self.assertEqual(set(frame['alt']), {'C', 'G', 'T'})
        self.assertTrue((frame['ref'] == 'A').all())

    def test_direct_stub_path_returns_none_for_missing_scorer(self):
        client = DirectClient()
        result = atlas.query_interval_chunked(
            client, 'chr1', 1001, 1002, 'OTHER', max_workers=1, max_retries=0)
        self.assertIsNone(result)

    def test_direct_stub_path_retries_single_page(self):
        # a throttled second page is retried without refetching the first
        client = DirectClient(fail_pages=1)
        with patch.object(atlas._Throttle, 'backoff'):
            result = atlas.query_interval_chunked(
                client, 'chr1', 1001, 1010, client.scorer,
                max_workers=1, max_retries=2)
        self.assertEqual([r[:3] for r in client._stub.requests],
                         [(1000, 1010, ''), (1000, 1010, 'more'),
                          (1000, 1010, 'more')])
        self.assertEqual(result.n_obs, 10 * 3)

    def test_missing_private_members_use_query_interval(self):
        from alphagenome.atlas import atlas as atlas_module

        class Client(DirectClient):
            def __init__(self):
                super().__init__()
                self.interval_calls = 0

            def query_interval(self, interval, requested_scorers, **kwargs):
                self.interval_calls += 1
                return {}

        client = Client()
        self.assertTrue(atlas._direct_path_available(client))
        with patch.dict(atlas_module.__dict__):
            del atlas_module.__dict__['_LIST_DENSE_VARIANT_SCORES_FIELD_MASKS']
            self.assertFalse(atlas._direct_path_available(client))
            result = atlas.query_interval_chunked(
                client, 'chr1', 1001, 1040, client.scorer,
                max_workers=1, max_retries=0)
        self.assertIsNone(result)
        self.assertEqual(client.interval_calls, 2)
        self.assertEqual(client._stub.requests, [])

    def test_backoff_does_not_overflow(self):
        throttle = atlas._Throttle()
        with patch.object(atlas.time, 'monotonic', return_value=0.0):
            delay = throttle.backoff(5000, max_delay=1.0)
        self.assertLessEqual(delay, 1.5)

    def test_wait_follows_extended_pause(self):
        # a pause extended by another worker while waiting is honoured
        throttle = atlas._Throttle()
        throttle._resume_at = time.monotonic() + 0.1

        def extend():
            time.sleep(0.05)
            with throttle._lock:
                throttle._resume_at = time.monotonic() + 0.3

        thread = threading.Thread(target=extend)
        thread.start()
        throttle.wait()
        thread.join()
        self.assertGreaterEqual(time.monotonic(), throttle._resume_at)

    def test_failed_chunk_stops_other_workers(self):
        class Client:
            def __init__(self):
                self.calls = 0

            def query_interval(self, interval, requested_scorers, **kwargs):
                self.calls += 1
                if interval.start == 1000:
                    time.sleep(0.05)
                    raise ValueError('bad request')
                raise RpcFailure(grpc.StatusCode.UNAVAILABLE)

        client = Client()
        start = time.monotonic()
        with patch.object(atlas._Throttle, 'backoff', short_backoff):
            with self.assertRaises(ValueError):
                atlas.query_interval_chunked(
                    client, 'chr1', 1001, 1064, 'AVI',
                    max_workers=2, max_retries=1000)
        # without stopping, the second worker would retry 1000 times
        self.assertLess(time.monotonic() - start, 5)
        self.assertLess(client.calls, 200)

    def test_later_failed_chunk_stops_earlier_retrying_chunk(self):
        # the second chunk fails while the first is still being throttled:
        # the query stops early and reports the second chunk's error
        class Client:
            def __init__(self):
                self.calls = 0

            def query_interval(self, interval, requested_scorers, **kwargs):
                self.calls += 1
                if interval.start == 1032:
                    raise ValueError('bad request')
                raise RpcFailure(grpc.StatusCode.UNAVAILABLE)

        client = Client()
        start = time.monotonic()
        with patch.object(atlas._Throttle, 'backoff', short_backoff):
            with self.assertRaisesRegex(ValueError, 'bad request'):
                atlas.query_interval_chunked(
                    client, 'chr1', 1001, 1128, 'AVI',
                    max_workers=2, max_retries=300)
        self.assertLess(time.monotonic() - start, 5)
        self.assertLess(client.calls, 50)

    def test_timeout_retry(self):
        calls = []

        def fetch():
            calls.append(1)
            if len(calls) == 1:
                raise TimeoutError('Deadline expired before operation could complete.')
            return 'ok'

        with patch.object(atlas._Throttle, 'backoff'):
            self.assertEqual(atlas._with_retries(fetch, atlas._Throttle(), 2), 'ok')
        self.assertEqual(len(calls), 2)
        self.assertTrue(atlas._is_retryable(RpcFailure(grpc.StatusCode.UNAVAILABLE)))
        self.assertFalse(atlas._is_retryable(RpcFailure(grpc.StatusCode.PERMISSION_DENIED)))


def run_suite():
    output = io.StringIO()
    result = unittest.TextTestRunner(stream=output).run(
        unittest.defaultTestLoader.loadTestsFromTestCase(AtlasRegressions))
    if not result.wasSuccessful():
        raise AssertionError(output.getvalue())
    return True


if __name__ == '__main__':
    run_suite()
