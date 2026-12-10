# Etapa 18 — Redução a livres de quadrados e cancelamento exato de fatores muito grandes

10/12/2026. Segunda iteração da rodada iniciada na Etapa 17. Resultados elementares e incondicionais para os coeficientes; a aplicação à redução de S usa RH via Etapa 17. Sem prova de Legendre ou novidade estabelecida.

## 1. Remoção das potências repetidas

Sejam X=n², H=2n+1, b=(n+1)², z=n^c com c>0 fixo da Etapa 17. Seja Y=floor(n^(2/3)). O número de inteiros X<l<b divisíveis por algum d² com inteiro d>z, d>=2, é

    O(H/z+n^(2/3)).

Prova: para z<d<=Y, conte múltiplos de d²; a soma é <=H sum_{d>z}d^-2+Y=O(H/z+Y). Para d>Y, escreva l=m d². Há m<=b/(Y+1)²=O(n^(2/3)). Para cada m, d pertence ao intervalo aberto (n/sqrt(m),(n+1)/sqrt(m)), de comprimento <=1, logo há no máximo um inteiro d. Somar m prova a cota, mesmo contando representações com multiplicidade. Para m=1 não há inteiro d estritamente entre n e n+1.

Se P^-(l)>z e l não é livre de quadrados, algum primo d>z tem d²|l. Por Etapa 17, tau(l)<<_c 1 e |b_R(l)|<=tau(l)log l. Portanto

    sum_{X<l<b, P^-(l)>z, mu(l)=0} W(l)|b_R(l)|
        <<_{c,W} (H/z+n^(2/3)) log n = o(n).

Este é um ganho de potência genuíno para os termos não livres de quadrados, para c fixo. Pode-se escrever O_{c,W}(n^(1-min(c,1/3)) log n). Não se precisa de uma estimativa de números livres de quadrados de densidade assintótica; o argumento explora os quadrados consecutivos.

## 2. Cancelamento de um fator primo dominante

Para p primo, p>R, p não divide m e 1<=m<=R, a seguinte identidade é exata, sem RH ou restrição de rugosidade:

    b_R(pm) = -Lambda_{>V}(m).

De fato, todo divisor r>R de pm contém p, pois divisores de m são <=R. Assim r=p d, d|m, mu(pd)=-mu(d) mesmo se d não for livre de quadrados, e

    b_R(pm) = -sum_{d|m}mu(d) alpha_V(m/d)
            = -(mu * 1 * Lambda_{>V})(m) = -Lambda_{>V}(m).

Se m=1, o coeficiente é zero. Se m não é potência de primo também é zero. No conjunto já livre de quadrados da §1, resta somente m primo >V. Em particular, para l livre de quadrados, com P^+(l)>b/R, o cofator m=l/P^+(l) é <R e o primo dominante é >R para os parâmetros da Etapa 16 (R²<b); assim os inteiros com três ou mais fatores primos nesse regime têm contribuição exatamente zero. Os semiprimos restantes nessa faixa contribuem -log m se m>V, e zero se m<=V.

Para qualquer l livre de quadrados composto, outra forma exata é

    b_R(l)=-sum_{p|l,p>V} log p * sum_{d|l/p,d<=R} mu(d).

A soma total de mu sobre divisores de l/p é zero, pois l/p>1. Em particular b_R(p)=0 para l primo p; não se deve usar esta última fórmula para l primo.

Esses cancelamentos são de coeficientes individuais, ao contrário da eliminação assinada da Etapa 17. Não fornecem uma cota inferior para a massa restante de semiprimos ou compostos com fatores equilibrados. A contribuição de semiprimos pode ser negativa da ordem de H.

## 3. Status

Combinando com a Etapa 17, para todo eta>0, fixa-se c>0 e obtém-se S(n)=H+B_restrito(n)+E(n), |E(n)|<=eta H+o(n), onde B_restrito percorre apenas l livres de quadrados, P^-(l)>n^c, com no máximo O_c(1) fatores primos, descartados os coeficientes exatamente nulos da §2. A próxima iteração controla faixas estreitas de divisores mediante um crivo de pares. Identidades verificadas em aritmética inteira; veja Etapa 19. Main e arquivos de prova upstream não foram modificados.
