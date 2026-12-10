# Etapa 29 — Custo da média de cortes: semiprimos e mudança dos sinais

10/12/2026. Continuação da Etapa 28. Resultado macroscópico incondicional e diagnóstico finito. Nenhuma cota pontual suficiente, prova de Legendre ou alegação de originalidade.

## 1. Semiprimos: fórmula e limite macroscópico

Para l=pq livre de quadrados, p<q, escreva a=2 log p/log l<1, x_q=2-a. Da Etapa 28, apenas d=1,p contribuem ao corte x_d<=1. Portanto

    C_m(pq)/log l = -(J_m(0)-J_m(a))/(2 Z_m).

Como K_m>=0, isto é não positivo. Alternativamente, para corte t fixo e V=1, b_t(pq)=-log p-1_{a>t}log q, exceto igualdade de medida zero para a integração em t.

Fixe c em (0,1), e conte os semiprimos p<q no bloco (N²,4N²) com p>floor(sqrt(pq))^c. Use W=1, não o kernel da janela. Para t fixo em (0,1), o limite da massa negativa dividida por 3N² é

    L(c,t)=integral_c^1 [1/(2-u) + 1_{u>t}/u] du
          =log(2-c)+log(1/max(c,t)).

Justificação: use u=log p/log N. Para p fixo e u fora de faixas O(1/log N) em torno das fronteiras c,t,1, o conjunto q em (N²/p,4N²/p) satisfaz as restrições de ordem e corte em todo o intervalo ou em nenhuma parte. PNT uniformemente nos argumentos >=N/2 fornece contagem de q ~(3N²)/(p log(N²/p)) e massa log q ~(3N²)/p. Multiplicando a primeira por log p e somando por Mertens, obtemos integral_c^1 du/(2-u); a segunda dá integral_max(c,t)^1 du/u. As faixas de fronteira, de largura arbitrariamente pequena, têm contribuição normalizada O_c(largura)+o(1) usando PNT superior e reciprocais de primos. Cortes móveis em n=floor(sqrt(l)) mudam os expoentes por O(1/log N). Para c fixo, a massa negativa normalizada é O_c(1) uniformemente em t, pois cada p>=N^c e <=2N contribui O(N²/p) antes de normalizar, e sum 1/p é limitada na faixa. Logo podemos integrar o limite em t com K_m. Depois deixe c->0 por convergência dominada (K_m(t)=O(t²) perto de 0):

    L_m = lim_{c->0} lim_{N->infty} massa negativa semiprimos/3N²
        = log 2+integral_0^1 K_m(t) log(1/t) dt.

É um limite duplo, não escolha de c variável com N. O cálculo numérico dá 1.521711028 e 1.688095238, respectivamente. O modelo contínuo para o corte t próximo de 1 tinha massa aproximadamente log 2, inferior a 1; a média distribui mais peso para cortes baixos, encarecendo os semiprimos.

Há também prova analítica de L_m>1. Seja T distribuída com densidade K_m. Então E T=integral_0^1 J_m(t)/((2-t)Z_m)dt. Como J_m(t)>=0 (é proporcional à função de sobrevivência) e 1/(1+x)<=1-x/2 para 0<=x<=1, temos

    E T <= integral_0^1 J_m(1-x)(1-x/2)dx/Z_m
          = 10487/20160 (m=1) ou 2981/6720 (m=2).

Ambas são <2/3. A avaliação é integração de polinômios racionais. Pela desigualdade -log t>=1-t e log 2>2/3 (por exemplo, integrar a tangente a 1/x em x=3/2 sobre [1,2]), L_m>1. Para c suficientemente pequeno e fixo a massa macroscópica de semiprimos também excede 1. Assim a estratégia de simplesmente omitir todas as parcelas positivas não pode fornecer uma cota superior a favor de Legendre para estas decomposições: somente a massa negativa de semiprimos já excede o orçamento H em média. Não é uma contradição com a Etapa 28, pois as parcelas positivas compensam essa massa. Nem uma impossibilidade de outras médias de corte.

## 2. Troca dos sinais: configuração equilibrada

Considere log-expoentes iguais x_i=2/j, um modelo algébrico do interior de regiões de fatores comparáveis, não primos reais iguais (l seria não livre de quadrados). As frações abaixo são avaliações exatas do coeficiente normalizado C_m/log l. A continuidade da fórmula de J_m cortada em t=1, onde J_m(1)=0, dá os mesmos sinais em uma vizinhança dessas configurações.

| j | K_1 | K_2 |
|---:|---:|---:|
|2|-1|-1|
|3|-466/729|-608/729|
|4|191/512|-81/1024|
|5|4056/3125|73586/78125|
|6|727/729|340/243|
|9|0|-1914674/1594323|
|10|5534/3125|0|

Os cinco fatores equilibrados, negativos na Etapa 24, tornam-se positivos nos dois modelos. Em contrapartida os triprimos equilibrados tornam-se negativos. A redução por paridade elimina apenas os j especificados, não toda contribuição de muitos fatores. Não é lícito escolher K_1 ou K_2 individualmente para cada l e manter a identidade aritmética da Etapa 28: essa escolha alteraria os modos zero e os erros de tipo I.

## 3. Testes efetivamente executados

Arquivo research/esmeralda/cutoff_average_test.py (biblioteca padrão Python).

    python research/esmeralda/cutoff_average_test.py --test
    python research/esmeralda/cutoff_average_test.py

Primeira execução: 4 falhas de comparações exatas porque sum do subconjunto vazio retornava int zero, e a expressão 1/(inteiro) acabava convertendo uma parcela em float. Corrigimos a identidade de soma para Q(0) e repetimos a execução. Versão final: 6/6 testes passaram em 0.814 s. Foram testados parâmetros racionais, integração exata do coeficiente (pela antiderivada), anulações de diferenças finitas para listas racionais distintas, semiprimos, mudança de sinal e orçamentos de expoentes. A positividade do peso em 101 amostras é só diagnóstico; a prova vem do sinal da derivada. Os testes não certificam RH, os teoremas de crivo, o limite de PNT, ou as estimativas de erros assintóticas.

Diagnóstico aritmético com fatoração segmentada somente nas quatro janelas, W=1, c=1/8 ilustrativo (não corresponde ao c pequeno requerido na Etapa 28). A condição de rugosidade é verificada exatamente por p_min^8>n, os logs são flutuantes. Os cortes dos coeficientes variam com l como na §1 da Etapa 28. Os números não representam a cota local do teorema, que exige o peso físico suavizado e escolhas específicas de eps,c.

| n | compostos rugosos livres de quadrados | positivo K1/H | negativo K1/H em módulo | positivo K2/H | negativo K2/H em módulo |
|---:|---:|---:|---:|---:|---:|
|256|156|0.157664605|1.294882588|0.098503270|1.540854454|
|1024|684|0.332518407|1.514983674|0.252351657|1.803857617|
|4096|2834|0.474869651|1.602515416|0.397057337|1.916794989|
|16384|8246|0.397082970|1.603082233|0.295673463|1.921970260|

A última janela termina em 16385²=268468225. Não houve crivo integral até esse extremo. O script também avalia numericamente o limite L_m por soma em malha 1/20000; a precisão do valor flutuante não é certificada. Hash Git do arquivo final executado: f25f4304f71950e895160742a34fd730287a4be6.

## 4. Decisão

As médias de corte obtiveram um mecanismo algébrico novo nesta investigação: anulação exata de uma paridade acima de certo grau, com transferência local condicional. Porém, o orçamento de semiprimos piora significativamente. Não consideramos essa mudança uma melhora no problema de positividade, nem um avanço sobre a margem de 40% da Etapa 22. Suspender a tentativa de fechar Legendre simplesmente por uma média positiva de cortes e descarte das contribuições de sinal favorável. Para retomá-la, exigir uma desigualdade assinada que aproveite os coeficientes positivos, ou uma construção que preserve os bons limites dos poucos fatores.

Na busca desta rodada também apareceu o preprint de Michael Ross, An Explicit Semiprime-Tail Bound in Square-Root Intervals and a One-Hypothesis Reduction for Primes in [4n²−n,4n²+n] (Zenodo, 2026), https://doi.org/10.5281/zenodo.22782458 . Foi consultado apenas o resumo; afirma uma cota explícita de semiprimos próximos de fatores equilibrados e identifica uma hipótese adicional de números rugosos. Não auditamos sua demonstração nem usamos sua cota como fato estabelecido. Uma investigação futura pode compará-la à Etapa 21, sem confundir a hipótese adicional com RH.

Outra direção útil é testar se a eliminação por paridade permite explorar diretamente a correlação entre as duas somas residuais, ou retornar ao critério localizado de Montgomery da Etapa 12 com pesos aritméticos. Qualquer nova tentativa deve produzir controle pontual, não mais uma reescrita sem ganho. Nenhuma nova cota sobre os semiprimos intermediários reais foi demonstrada nesta rodada.

Main preservada, nenhum merge, PR upstream, build remoto ou gasto externo iniciado. Provas em texto; formalização Lean, revisão independente e avaliação de originalidade continuam pendentes. Legendre permanece em aberto.
