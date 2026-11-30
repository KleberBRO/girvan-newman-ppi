"""Carregamento e preparação de conjuntos de dados biológicos."""

from .string_loader import (
    carregar_string,
    filtrar_interacoes_fisicas,
    construir_grafo_fisico,
    obter_maior_componente,
    obter_maiores_componentes,
)

__all__ = [
    "carregar_string",
    "filtrar_interacoes_fisicas",
    "construir_grafo_fisico",
    "obter_maior_componente",
    "obter_maiores_componentes",
]
