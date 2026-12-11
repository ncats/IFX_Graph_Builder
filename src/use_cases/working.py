
from src.use_cases.pharos.build_target_graph import main as build_target_graph
from src.use_cases.pharos.build_pharos import main as build_pharos
from src.use_cases.pharos.build_tcrd import main as build_tcrd
from src.use_cases.pounce.build_pounce import main as build_pounce
from src.use_cases.pounce.convert_graph_pounce_to_mysql import main as convert_pounce_to_mysql

if __name__ == "__main__":
    if build_pounce():
        convert_pounce_to_mysql()
    build_pharos()
    build_tcrd()
    build_target_graph()
