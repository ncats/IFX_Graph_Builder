import csv
import gzip
import os
import re
import sqlite3
import tempfile
import time
from collections import defaultdict
from typing import Dict, Generator, Iterable, Iterator, List, Optional, Set, Tuple, Union

from src.constants import DataSourceName, Prefix
from src.interfaces.input_adapter import InputAdapter
from src.models.datasource_version_info import DatasourceVersionInfo
from src.models.disease import Disease, DiseaseAssociationDetail, TINXImportanceEdge
from src.models.node import EquivalentId, Node, Relationship
from src.models.protein import Protein


class TINXAdapter(InputAdapter):
    progress_every = 1000
    batch_size = 1000
    _pmid_token_pattern = re.compile(r"\S+")

    def __init__(
        self,
        data_source,
        max_proteins: Optional[int] = None,
        max_diseases: Optional[int] = None,
        max_pairs: Optional[int] = None,
    ):
        self.protein_mentions_file_path = str(data_source.file("human_textmining_mentions.tsv.gz"))
        self.disease_mentions_file_path = str(data_source.file("disease_textmining_mentions.tsv.gz"))
        self.version_info = data_source.version_info()
        self.max_proteins = max_proteins
        self.max_diseases = max_diseases
        self.max_pairs = max_pairs

    def get_datasource_name(self) -> DataSourceName:
        return DataSourceName.TINX

    def get_version(self) -> DatasourceVersionInfo:
        return self.version_info

    def get_all(self) -> Generator[List[Union[Node, Relationship]], None, None]:
        print("TIN-X: building protein PMID counts")
        pmid_to_protein_count = self._build_protein_pmid_counts()
        print(
            f"TIN-X: built protein PMID counts for {len(pmid_to_protein_count)} pmids "
            f"across {sum(pmid_to_protein_count.values())} protein-pmid mentions"
        )

        print("TIN-X: building disease PMID counts")
        pmid_to_disease_count = self._build_disease_pmid_counts()
        print(
            f"TIN-X: built disease PMID counts for {len(pmid_to_disease_count)} pmids "
            f"across {sum(pmid_to_disease_count.values())} disease-pmid mentions"
        )

        print("TIN-X: emitting protein novelty")
        yield from self._yield_protein_novelty(pmid_to_protein_count)
        print("TIN-X: emitting disease novelty")
        yield from self._yield_disease_novelty(pmid_to_disease_count)

    def _build_protein_pmid_counts(self) -> Dict[str, int]:
        pmid_to_protein_count: Dict[str, int] = defaultdict(int)
        for loaded_proteins, (protein_id, pmids) in enumerate(self._iter_protein_mentions(), start=1):
            for pmid in pmids:
                pmid_to_protein_count[pmid] += 1
            if loaded_proteins % self.progress_every == 0:
                print(
                    f"TIN-X: indexed {loaded_proteins} proteins into "
                    f"{len(pmid_to_protein_count)} unique pmids"
                )
        return pmid_to_protein_count

    def _build_disease_pmid_counts(self) -> Dict[str, int]:
        pmid_to_disease_count: Dict[str, int] = defaultdict(int)
        for loaded_diseases, (_, pmids) in enumerate(self._iter_disease_mentions(), start=1):
            for pmid in pmids:
                pmid_to_disease_count[pmid] += 1
            if loaded_diseases % self.progress_every == 0:
                print(
                    f"TIN-X: indexed {loaded_diseases} diseases into "
                    f"{len(pmid_to_disease_count)} unique pmids"
                )
        return pmid_to_disease_count

    def _yield_protein_novelty(self, pmid_to_protein_count: Dict[str, int]) -> Generator[List[Protein], None, None]:
        batch: List[Protein] = []
        emitted = 0
        for protein_id, pmids in self._iter_protein_mentions():
            novelty = self._compute_novelty(pmids, pmid_to_protein_count)
            if novelty is None:
                continue
            batch.append(
                Protein(
                    id=EquivalentId(id=protein_id, type=Prefix.ENSEMBL).id_str(),
                    novelty=[novelty],
                )
            )
            emitted += 1
            if len(batch) >= self.batch_size:
                print(f"TIN-X: yielding {len(batch)} protein novelty nodes ({emitted} total)")
                yield batch
                batch = []
        if batch:
            print(f"TIN-X: final protein novelty batch {len(batch)} ({emitted} total)")
            yield batch

    def _yield_disease_novelty(self, pmid_to_disease_count: Dict[str, int]) -> Generator[List[Disease], None, None]:
        batch: List[Disease] = []
        emitted = 0
        for doid, pmids in self._iter_disease_mentions():
            novelty = self._compute_novelty(pmids, pmid_to_disease_count)
            if novelty is None:
                continue
            batch.append(
                Disease(
                    id=doid,
                    novelty=[novelty],
                )
            )
            emitted += 1
            if len(batch) >= self.batch_size:
                print(f"TIN-X: yielding {len(batch)} disease novelty nodes ({emitted} total)")
                yield batch
                batch = []
        if batch:
            print(f"TIN-X: final disease novelty batch {len(batch)} ({emitted} total)")
            yield batch

    def _iter_protein_mentions(self) -> Generator[Tuple[str, Set[str]], None, None]:
        for protein_id, raw_pmids in self._iter_protein_mention_fields():
            pmids = self._parse_pmid_field(raw_pmids)
            if pmids:
                yield protein_id, pmids

    def _iter_protein_mention_fields(self) -> Generator[Tuple[str, str], None, None]:
        seen_proteins: Set[str] = set()
        with self._open_text(self.protein_mentions_file_path) as handle:
            for raw_line in handle:
                row = raw_line.rstrip("\n").split("\t", 1)
                if len(row) < 2:
                    continue
                protein_id = row[0].strip()
                if not protein_id.startswith("ENSP") or protein_id in seen_proteins:
                    continue
                seen_proteins.add(protein_id)
                yield protein_id, row[1]
                if self.max_proteins is not None and len(seen_proteins) >= self.max_proteins:
                    break

    def _iter_disease_mentions(self) -> Generator[Tuple[str, Set[str]], None, None]:
        for doid, raw_pmids in self._iter_disease_mention_fields():
            pmids = self._parse_pmid_field(raw_pmids)
            if pmids:
                yield doid, pmids

    def _iter_disease_mention_fields(self) -> Generator[Tuple[str, str], None, None]:
        seen_diseases: Set[str] = set()
        with self._open_text(self.disease_mentions_file_path) as handle:
            for raw_line in handle:
                row = raw_line.rstrip("\n").split("\t", 1)
                if len(row) < 2:
                    continue
                doid = self._normalize_doid(row[0].strip())
                if doid is None or doid in seen_diseases:
                    continue
                seen_diseases.add(doid)
                yield doid, row[1]
                if self.max_diseases is not None and len(seen_diseases) >= self.max_diseases:
                    break

    @staticmethod
    def _open_text(file_path: str):
        if file_path.endswith(".gz"):
            return gzip.open(file_path, "rt", encoding="utf-8", errors="replace")
        return open(file_path, "r", encoding="utf-8", errors="replace")

    @staticmethod
    def _parse_pmid_field(raw_pmids: str) -> Set[str]:
        return {pmid for pmid in TINXAdapter._iter_pmid_tokens(raw_pmids)}

    @classmethod
    def _iter_pmid_tokens(cls, raw_pmids: str) -> Iterator[str]:
        for match in cls._pmid_token_pattern.finditer(raw_pmids):
            yield match.group(0)

    @staticmethod
    def _compute_novelty(entity_pmids: Iterable[str], pmid_counts: Dict[str, int]) -> Optional[float]:
        denominator = 0.0
        for pmid in entity_pmids:
            count = pmid_counts.get(pmid, 0)
            if count > 0:
                denominator += 1.0 / count
        if denominator == 0.0:
            return None
        return 1.0 / denominator

    @staticmethod
    def _normalize_doid(value: Optional[str]) -> Optional[str]:
        if not value:
            return None
        if value.startswith("DOID:"):
            return value
        match = re.search(r"/obo/DOID_(\d+)$", value)
        if match:
            return f"DOID:{match.group(1)}"
        return None


class TINXImportanceFileAdapter(TINXAdapter):
    batch_size = 100_000
    sqlite_batch_size = 100_000
    sqlite_stage_disease_batch_size = 500
    sqlite_progress_opcode_interval = 1_000_000
    sqlite_progress_log_interval_seconds = 300.0

    def get_all(self) -> Generator[List[Union[Node, Relationship]], None, None]:
        temp_db_path = None
        conn = None
        try:
            with tempfile.NamedTemporaryFile(prefix="tinx_importance_", suffix=".sqlite", delete=False) as handle:
                temp_db_path = handle.name

            print(f"TIN-X importance: staging in sqlite at {temp_db_path}")
            conn = sqlite3.connect(temp_db_path)
            self._configure_sqlite(conn)
            self._create_sqlite_tables(conn)
            self._time_sqlite_phase("protein load", self._load_protein_mentions_into_sqlite, conn)
            self._time_sqlite_phase("disease load", self._load_disease_mentions_into_sqlite, conn)
            self._time_sqlite_phase("PMID count build", self._build_sqlite_count_tables, conn)
            self._time_sqlite_phase("importance-stage build", self._build_importance_stage_table, conn)
            yield from self._yield_importance_edges(conn)
        finally:
            if conn is not None:
                conn.close()
            if temp_db_path and os.path.exists(temp_db_path):
                os.unlink(temp_db_path)

    @staticmethod
    def _configure_sqlite(conn: sqlite3.Connection) -> None:
        conn.execute("PRAGMA journal_mode=OFF")
        conn.execute("PRAGMA synchronous=OFF")
        conn.execute("PRAGMA temp_store=FILE")
        conn.execute("PRAGMA cache_size=-200000")

    @staticmethod
    def _create_sqlite_tables(conn: sqlite3.Connection) -> None:
        conn.execute("CREATE TABLE protein_mentions (protein_id TEXT NOT NULL, pmid TEXT NOT NULL)")
        conn.execute("CREATE TABLE disease_mentions (doid TEXT NOT NULL, pmid TEXT NOT NULL)")
        conn.commit()

    def _load_protein_mentions_into_sqlite(self, conn: sqlite3.Connection) -> None:
        print("TIN-X importance: loading protein mentions into sqlite")
        batch: List[Tuple[str, str]] = []
        loaded_proteins = 0
        total_rows = 0
        for protein_id, raw_pmids in self._iter_protein_mention_fields():
            loaded_proteins += 1
            for pmid in self._iter_pmid_tokens(raw_pmids):
                batch.append((protein_id, pmid))
                if len(batch) >= self.sqlite_batch_size:
                    total_rows += self._flush_sqlite_mentions_batch(
                        conn,
                        "INSERT INTO protein_mentions (protein_id, pmid) VALUES (?, ?)",
                        batch,
                    )
                    print(
                        f"TIN-X importance: loaded {loaded_proteins} proteins and "
                        f"{total_rows} protein-pmid rows"
                    )
        if batch:
            total_rows += self._flush_sqlite_mentions_batch(
                conn,
                "INSERT INTO protein_mentions (protein_id, pmid) VALUES (?, ?)",
                batch,
            )
        print(
            f"TIN-X importance: finished protein load with {loaded_proteins} proteins "
            f"and {total_rows} protein-pmid rows"
        )
        conn.execute("CREATE INDEX protein_mentions_pmid_idx ON protein_mentions (pmid)")
        conn.commit()

    def _load_disease_mentions_into_sqlite(self, conn: sqlite3.Connection) -> None:
        print("TIN-X importance: loading disease mentions into sqlite")
        batch: List[Tuple[str, str]] = []
        loaded_diseases = 0
        total_rows = 0
        for doid, raw_pmids in self._iter_disease_mention_fields():
            loaded_diseases += 1
            for pmid in self._iter_pmid_tokens(raw_pmids):
                batch.append((doid, pmid))
                if len(batch) >= self.sqlite_batch_size:
                    total_rows += self._flush_sqlite_mentions_batch(
                        conn,
                        "INSERT INTO disease_mentions (doid, pmid) VALUES (?, ?)",
                        batch,
                    )
                    print(
                        f"TIN-X importance: loaded {loaded_diseases} diseases and "
                        f"{total_rows} disease-pmid rows"
                    )
        if batch:
            total_rows += self._flush_sqlite_mentions_batch(
                conn,
                "INSERT INTO disease_mentions (doid, pmid) VALUES (?, ?)",
                batch,
            )
        print(
            f"TIN-X importance: finished disease load with {loaded_diseases} diseases "
            f"and {total_rows} disease-pmid rows"
        )
        conn.execute("CREATE INDEX disease_mentions_pmid_idx ON disease_mentions (pmid)")
        conn.execute("CREATE INDEX disease_mentions_doid_idx ON disease_mentions (doid)")
        conn.commit()

    @staticmethod
    def _flush_sqlite_mentions_batch(
        conn: sqlite3.Connection,
        insert_sql: str,
        batch: List[Tuple[str, str]],
    ) -> int:
        if not batch:
            return 0
        row_count = len(batch)
        conn.executemany(insert_sql, batch)
        batch.clear()
        conn.commit()
        return row_count

    @staticmethod
    def _build_sqlite_count_tables(conn: sqlite3.Connection) -> None:
        print("TIN-X importance: building PMID count tables")
        conn.execute("""
            CREATE TABLE pmid_protein_count AS
            SELECT pmid, COUNT(*) AS n
            FROM protein_mentions
            GROUP BY pmid
        """)
        conn.execute("CREATE UNIQUE INDEX pmid_protein_count_idx ON pmid_protein_count (pmid)")
        conn.execute("""
            CREATE TABLE pmid_disease_count AS
            SELECT pmid, COUNT(*) AS n
            FROM disease_mentions
            GROUP BY pmid
        """)
        conn.execute("CREATE UNIQUE INDEX pmid_disease_count_idx ON pmid_disease_count (pmid)")
        conn.commit()

    @staticmethod
    def _time_sqlite_phase(label: str, fn, conn: sqlite3.Connection) -> None:
        start = time.monotonic()
        fn(conn)
        elapsed = time.monotonic() - start
        print(f"TIN-X importance: {label} completed in {elapsed:.1f}s")

    @staticmethod
    def _build_importance_stage_table(conn: sqlite3.Connection) -> None:
        print("TIN-X importance: building importance stage table")
        conn.execute("""
            CREATE TABLE tinx_importance_stage (
                doid TEXT NOT NULL,
                protein_id TEXT NOT NULL,
                importance REAL NOT NULL
            )
        """)
        conn.commit()

        all_doids = [row[0] for row in conn.execute("SELECT DISTINCT doid FROM disease_mentions ORDER BY doid")]
        total_diseases = len(all_doids)
        if total_diseases == 0:
            return

        batch_size = TINXImportanceFileAdapter.sqlite_stage_disease_batch_size
        total_batches = (total_diseases + batch_size - 1) // batch_size
        started_at = time.monotonic()
        stage_rows_total = 0

        for batch_index, offset in enumerate(range(0, total_diseases, batch_size), start=1):
            disease_batch = all_doids[offset:offset + batch_size]
            placeholders = ", ".join("?" for _ in disease_batch)
            before_changes = conn.total_changes
            conn.execute(
                f"""
                INSERT INTO tinx_importance_stage (doid, protein_id, importance)
                SELECT
                    dm.doid AS doid,
                    pm.protein_id AS protein_id,
                    SUM(1.0 / (ppc.n * dpc.n)) AS importance
                FROM disease_mentions dm
                JOIN protein_mentions pm ON pm.pmid = dm.pmid
                JOIN pmid_protein_count ppc ON ppc.pmid = dm.pmid
                JOIN pmid_disease_count dpc ON dpc.pmid = dm.pmid
                WHERE dm.doid IN ({placeholders})
                GROUP BY dm.doid, pm.protein_id
                HAVING importance > 0
                """,
                disease_batch,
            )
            conn.commit()
            inserted_rows = conn.total_changes - before_changes
            stage_rows_total += inserted_rows
            elapsed = time.monotonic() - started_at
            processed_diseases = min(offset + batch_size, total_diseases)
            print(
                f"TIN-X importance: stage batch {batch_index}/{total_batches} committed "
                f"({processed_diseases}/{total_diseases} diseases, "
                f"{stage_rows_total} stage rows, +{inserted_rows} this batch, {elapsed:.1f}s elapsed)"
            )

        print("TIN-X importance: building stage-table index")
        started_at = time.monotonic()
        progress_state = {"last_log_at": started_at}

        def progress_handler() -> int:
            now = time.monotonic()
            if now - progress_state["last_log_at"] >= TINXImportanceFileAdapter.sqlite_progress_log_interval_seconds:
                elapsed = now - started_at
                print(f"TIN-X importance: stage-table index build still running after {elapsed:.1f}s")
                progress_state["last_log_at"] = now
            return 0

        conn.set_progress_handler(
            progress_handler,
            TINXImportanceFileAdapter.sqlite_progress_opcode_interval,
        )
        try:
            conn.execute(
                "CREATE UNIQUE INDEX tinx_importance_stage_idx "
                "ON tinx_importance_stage (doid, protein_id)"
            )
        finally:
            conn.set_progress_handler(None, 0)
        conn.commit()

    def _yield_importance_edges(self, conn: sqlite3.Connection) -> Generator[List[TINXImportanceEdge], None, None]:
        print("TIN-X importance: streaming importance edges from stage table")
        start = time.monotonic()
        row_cursor = conn.execute("""
            SELECT doid, protein_id, importance
            FROM tinx_importance_stage
            ORDER BY doid, protein_id
        """)
        batch: List[TINXImportanceEdge] = []
        pair_count = 0
        processed_diseases = 0
        last_doid = None
        for doid, protein_id, importance in row_cursor:
            if doid != last_doid:
                processed_diseases += 1
                last_doid = doid
                if processed_diseases % self.progress_every == 0:
                    print(
                        f"TIN-X importance: streamed {processed_diseases} diseases "
                        f"and emitted {pair_count} total pairs"
                    )
            batch.append(
                TINXImportanceEdge(
                    start_node=Protein(id=EquivalentId(id=protein_id, type=Prefix.ENSEMBL).id_str()),
                    end_node=Disease(id=doid),
                    details=[
                        DiseaseAssociationDetail(
                            source="TIN-X",
                            source_object_id=doid,
                            source_subject_id=EquivalentId(id=protein_id, type=Prefix.ENSEMBL).id_str(),
                            subject_type="protein",
                            doid=doid,
                            importance=[float(importance)],
                        )
                    ],
                )
            )
            pair_count += 1
            if len(batch) >= self.batch_size:
                print(
                    f"TIN-X importance: yielding {len(batch)} staged edges "
                    f"after {processed_diseases} diseases and {pair_count} total pairs"
                )
                yield batch
                batch = []
            if self.max_pairs is not None and pair_count >= self.max_pairs:
                break
        if batch:
            print(
                f"TIN-X importance: final batch {len(batch)} edges "
                f"after {processed_diseases} diseases and {pair_count} total pairs"
            )
            yield batch
        elapsed = time.monotonic() - start
        print(f"TIN-X importance: stage streaming completed in {elapsed:.1f}s")
