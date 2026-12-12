# Etapa 71 — Fronteira geométrica assimétrica de incidências acima da raiz

11/12/2026. Base f18d64f8f60053aa276b8ced088fc54b3dd3eed3. Lidas 67–70 no HEAD e 34–35 no commit cab7e815b196141927deb0db14c96c5bd9d8a7af. Retomamos a prova da Etapa 70 antes de sua perda R >> sqrt D. Obtemos uma extensão pontual concreta até n^1.16 em um setor assimétrico; não alcançamos a região equilibrada n^(4/3). Incondicional em RH, sem reivindicação de prioridade.

## 1. Enunciado

X=n², H=2n+1, W(t)=w((t-X)/H), w(v)=30v²(1-v)² em [0,1], zero fora. Fixe eps=1/100000, eta=eps/4. Considere p,q primos nas bandas

    n^0.33 <= p <= n^0.34, n^0.82 <= q <= n^0.83,

com corte adicional pq<=n^(29/25)=n^1.16. Para I qualquer subintervalo de [n^1.15,n^1.16], Q inteiro 1<=Q<=n^eps e pesos complexos separáveis alpha(p),gamma(q) de módulo <=1, possivelmente móveis, seja

    M = sum_{(t,Q)=1} mu²(t) W(t)
           sum_{p,q nas bandas, pq in I, pq|t} alpha(p)gamma(q).

Os primos são distintos automaticamente, sem fator 2. Uniformemente nos parâmetros indicados,

    M = H delta(Q) sum_{p,q nas bandas, pq in I, (pq,Q)=1}
                      alpha(p)gamma(q)/[(p+1)(q+1)]
         + O(n^(1-eta)),

    delta(Q)=zeta(2)^(-1) prod_{l|Q} l/(l+1).

É uma estimativa de incidências somadas, não para cada par isolado. Não pressupõe as assíntotas centradas 63–65.

## 2. Prova

As seções 2–4 da Etapa 70 aplicam-se antes da perda geométrica. Trunque mu²(t)=sum_{a²|t} mu(a) em a<=T=floor(n^eps). Os primos marcados excedem T, logo (a,pq)=1. A cauda tem suporte em O(H/T+n^(2/3)) inteiros: conte múltiplos de a² até a=n^(2/3), depois fixe t/a² (no máximo um a por cofator). Custa O(n^(1-eta)), pois cada t tem O(1) pares admissíveis, tau(t)<<n^(eps/4) e W é limitado. Para (pq,Q)=1 e (a,Q)=1, expanda a coprimalidade por e|rad(Q), com coeficiente mu(e); b=a²e. Poisson em j, d=pq, fornece

    sum_j W(bdj) = H/(bd) sum_{h in Z} what(h H/(bd)) exp(-2pi i h n²/(bd)).

A frequência zero restaurada (a>T) tem erro O(H log³(n)/T), pois a soma de 1/(pq) é O(log² n) e a de 1/e é O(log n). O fator de Euler é rho(Q) sum_{(a,Q)=1}mu(a)/a²=delta(Q). Substituir 1/(pq) por 1/[(p+1)(q+1)] custa O(H n^-0.33 log² n), pela desigualdade 1-(1+1/p)^-1(1+1/q)^-1<=1/p+1/q. Todas essas caudas são O(n^(1-eta)).

Em caixa diádica p~P,q~R, PR~D, d~D, particione o lado p em blocos de comprimento L=floor(n^(13/40)) (n^0.325), com L<<P, pois P>>n^0.33. Cauchy-Schwarz no lado q remove seu coeficiente. Na correlação entre p,p' distintos do mesmo bloco, Delta=|p-p'|<=L, a fase em r tem segunda derivada de módulo comparável a F Delta/R, F=|h|n²/(bD²). Cortes de produto simultâneos restringem r a uma interseção de intervalos; filtros individuais são incorporados nos coeficientes. O teste da segunda derivada de van der Corput dá

    |sum_r exp(-2pi i h n²(1/p-1/p')/(b r))|
      << R [(F L/R)^(1/2)+(F R)^(-1/2)].

Fonte consultada e página conferida visualmente nesta rodada: Graham e Kolesnik, Van der Corput's Method of Exponential Sums, Teorema 2.2, p.8, https://assets.cambridge.org/97805213/39278/excerpt/9780521339278_excerpt.pdf . A comparabilidade de f'' é uniforme na caixa. A diagonal custa LR antes de Cauchy-Schwarz; somar O(P/L) blocos, inclusive o último incompleto, dá

    |S_h(J;P,R)| << D [L^(-1/2)+(F L/R)^(1/4)+(F R)^(-1/4)]

para todo subintervalo J de [D,2D] (com I incorporado).

U=bD/H>=1/3. Por integração por partes para w e v w (ambos C¹ na extensão por zero, com segunda derivada limitada por partes e terceira derivada integrável por partes), |what(u)|+|what'(u)|<<min(1,|u|^-3). Logo H/(bd) what(hH/(bd)) tem supremo e variação total O(U^-1(1+|h|/U)^-2) no bloco: diferenciar em d dá 1/d vezes termos com what e u what'. Por soma parcial e a estimativa

    sum_{h>=1} U^-1(1+h/U)^-2 h^j << U^j, j=0,1/4,-1/4

(separar h<=U e h>U; U>=1/3), a soma absoluta das majorantes dos modos por caixa é

    << D L^(-1/2) + D^(3/4) (n L/R)^(1/4)
                    + D^(5/4) (n R)^(-1/4).              (1)

O fator b cancela; não se ignora frequência alta. Mantemos R em vez de substituir por sqrt D. Para D<=n^1.16, R>>n^0.82, L~n^0.325, os três expoentes máximos são 0.9975, 0.99625, 0.995. Somar O(log³ n) caixas/blocos e no máximo n^(2eps) pares a,e dá O(n^0.999), menor que O(n^(1-eta)). Todas as etapas estão na faixa explicitada, o que fecha a prova. A expansão de Poisson converge absolutamente.

## 3. Fronteira deste majorante, não uma barreira geral

Escreva D~n^(1+s), R~n^r, P~n^(1+s-r), L~n^ell, s>0, P<=R. Os expoentes de (1) são

    1+s-ell/2,
    1+3s/4+(ell-r)/4,
    1+5s/4-r/4.

Para todos serem <1 com L<=P e folga estrita, basta escolher

    2s<ell<min(r-3s,1+s-r), r>5s.

A região geométrica com folga, antes do custo do módulo/caudas, é r>5s, r<1-s, r>=(1+s)/2. Para cada ponto interior, eps suficientemente pequeno em função das folgas conserva economia de potência (desde que os fatores marcados excedam T). Não afirmamos uniformidade com eps fixo arbitrariamente perto da fronteira. Para s>=1/6, r>5s e r<1-s são incompatíveis. Mesmo permitindo L=P, a primeira condição de economia continua estrita. Para 0<s<1/6, há escolhas interiores. Para caixas equilibradas r=(1+s)/2, permanece s<1/9. Assim 7/6 é o supremo do nível que ESTE majorante permite para alguma geometria assimétrica, não uma estimativa uniforme até 7/6. Não excluímos métodos mais fortes, nem alegamos obstáculo para a distribuição aritmética real.

## 4. Consequência para os triplos invisíveis

Se t=pqj está na janela, p,q nas bandas acima e j é primo, então j>n^0.84>q e j<=(1+o(1))n^0.85<n para n grande. Os três pares excedem n^1.1: pq>=n^1.15, pj>pq e qj>pq. Esses triplos são invisíveis na geometria da Etapa 67 ao nível D=n^1.1, mesmo com a observação da Etapa 70. A nova incidência os detecta. No contramodelo de sinais da Etapa 67, semiprimos e primos não contribuem a uma incidência de divisor próprio pq<=n^1.16<n²; as massas dos triplos só diminuem. Se a nova observação for preservada a menos de O(n^(1-eta)), a massa retirada desses triplos é O(n^(1-eta)), usando pesos 1, Q=1 e I=[n^1.15,n^1.16]. Não estendemos isso a perturbações com adições em outros setores. Os triplos equilibrados p,q,j~n^(2/3) permanecem fora do alcance. Não há nova cota superior decisiva de E_Q ou melhoria no orçamento de quadrados próprios.

## 5. Testes efetivamente executados

asymmetric_long_divisor_geometry_test.js: corpo de run executado no ambiente V8. A primeira tentativa falhou no teste de geometria porque o retângulo sem corte adicional pode atingir n^1.17. Corrigimos o código para aplicar o corte pq<=floor(n^1.16) em ambas as enumerações e no termo principal, e reexecutamos integralmente. Duas enumerações distintas (fixar p,q e percorrer cofatores; fixar p,j e percorrer q). Cortes inteiros de potência por BigInt, W em numeradores inteiros com denominador H^4, somas assinadas e não assinadas comparadas, Q=1,6,30,101; checagem de livre de quadrados via SPF do cofator e coprimalidade com p,q. 4845 verificações de incidência, intervalo, ordem e pesos; 4832 verificações geométricas; 9 verificações de expoentes (unidades de 1/400000) e fronteira. O termo principal usa ponto flutuante; Q>1 fora da faixa assintótica nesses n. A tabela não certifica a estimativa analítica; bandas finitas esparsas.

Resultados Q=1 (M e main divididos por H):
{"n":4096,"Q":1,"ps":0,"qs":11,"incidences":0,"triples":0,"M":0,"main":0}
{"n":16384,"Q":1,"ps":0,"qs":32,"incidences":0,"triples":0,"M":0,"main":0}
{"n":65536,"Q":1,"ps":2,"qs":118,"incidences":29,"triples":4,"M":0.00009565912110069832,"main":0.00010388415048508998}
{"n":262144,"Q":1,"ps":1,"qs":359,"incidences":26,"triples":3,"M":0.000036300864834126095,"main":0.000034782056165275806}
{"n":1048576,"Q":1,"ps":4,"qs":1124,"incidences":417,"triples":43,"M":0.0001309577694863209,"main":0.00012216599770199934}
{"n":1048583,"Q":1,"ps":4,"qs":1124,"incidences":427,"triples":32,"M":0.00011807194690443705,"main":0.00012216599770199934}

Exemplos físicos de triplos invisíveis na Etapa 70, detectados pela 71:
{"n":65536,"t":4295080747,"p":41,"q":9041,"j":11587}
{"n":65536,"t":4295067709,"p":41,"q":9203,"j":11383}
{"n":65536,"t":4295080501,"p":41,"q":9311,"j":11251}
{"n":65536,"t":4295020987,"p":43,"q":8951,"j":11159}
{"n":262144,"t":68719800287,"p":67,"q":27901,"j":36761}

Decisão: aproveitar a geometria assimétrica e explicitar o limite do majorante em vez de presumir a extensão a n^(4/3). O próximo passo precisa alterar o mecanismo de cancelamento para alcançar a região equilibrada. Sem revisão independente, Lean, originalidade estabelecida ou limiar efetivo. Legendre e RH em aberto. Sem force, merge, PR, build remoto oneroso ou gastos externos solicitados.
